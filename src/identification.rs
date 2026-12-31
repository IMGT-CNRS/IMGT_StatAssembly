//! # IMGT/StatAssembly identification
//!
//! This software analyzes BAM files to determine confidence levels on immunogenetic loci
//! (specifically Immunoglobulin\[IG\] and T-cell receptor\[TR\] loci) as well as allele confidence.
//!
//! It was created and used by the IMGT Team (<https://www.imgt.org>).
//!
//! ## License
//!
//! Available under the EUPL license.
//!
//! ## Authors
//!
//! Made by Guilhem Zeitoun and the IMGT Team.
//!
//! ## Module
//!
//! Automatic locus identification.
//! Locates IG/TR loci on an assembly by BLASTing it against the IMGT/GENE-DB reference
//! and aligning IMGT "bornes" (locus boundary sequences) with a long-read aligner.
//!

use bio::io::fasta;
use itertools::Itertools;
use rammap::Aligner;
use reqwest::{StatusCode, header};

use crate::{
    BORNES, LOCUSSEPARATOR, TIMEOUT_IN_MN, getassemblyreader, printpotentialbornes,
    r#struct::{
        Args, Blast, Blastcalc, Blastlevel, Blastmatch, Filecrea, Haplotype, Locus, LocusHaplo,
        LocusInfos, Name, Position, Positionstrand, Species, Status, Strand,
    },
    submissions::{
        BORNESLINK, MOTIFLINK, RELEASELINK, REQUESTCLIENT, VQUESTLINK, checkoverlap, fileincache,
        getprogressbar, losatcommand, speciesandorphonfiltering,
    },
};
use std::{
    cmp::{Ordering, max, min},
    collections::{BTreeMap, BTreeSet, HashMap},
    env,
    fs::File,
    io::{
        self, BufReader, Cursor,
        ErrorKind::{self, InvalidFilename, InvalidInput},
        Read, Write,
    },
    path::{Path, PathBuf},
    str::FromStr,
    sync::{Arc, mpsc::channel},
    thread::{self, ScopedJoinHandle, sleep},
    time::Duration,
};
#[allow(clippy::type_complexity)]
/// Runs BLAST (reference vs assembly) and the bornes alignment concurrently in scoped threads, with a global timeout.
pub(crate) fn threadlaunch<T>(
    referencepath: Filecrea,
    subject: T,
    args: &Args,
    bornespath: Option<Filecrea>,
) -> io::Result<(Vec<Blast>, Option<Option<Vec<Blastmatch>>>)>
where
    T: AsRef<Path> + Clone + Send + Sync,
{
    thread::scope(|s| {
        let subjectbis = subject.as_ref().to_path_buf();
        let _ = File::open(subject.as_ref())?; //Check subject can be opened and drop it directly
        let blast = s.spawn(move || {
            let b = match losatcommand(referencepath, subjectbis.into(), Blastlevel::default()) {
                Ok(b) => b,
                Err(e) => {
                    return Err(io::Error::new(ErrorKind::InvalidData, e));
                }
            };
            Ok(b)
        });
        let (sender, receiver) = channel();
        let sender = Arc::new(sender);
        if let Some(b) = bornespath.as_ref() {
            let _ = File::open(b.getpath())?;
        };
        let bornes = bornespath.as_ref().map(|b| {
            s.spawn(move || {
                match receiver.recv_timeout(Duration::from_mins(TIMEOUT_IN_MN)) {
                    Ok("kill") => {
                        eprintln!("aborted by main");
                        return None;
                    }
                    Ok(_) => (),
                    Err(e) => {
                        eprintln!("Error is {e}");
                        return None;
                    }
                };
                let aligner = Aligner::from_fasta(
                    subject.as_ref().display().to_string().as_str(),
                    rammap::Preset::Asm20,
                )
                .map_err(|d| {
                    eprintln!("Unable to set aligner. Error is {d}");
                })
                .ok()?;
                let options = rammap::MapOpts {
                    cs: Some(true),
                    ..Default::default()
                };
                let read = fasta::Reader::from_file(b.getpath()).ok()?;
                let mut aligns: Vec<Blastmatch> = Vec::new();
                for seq in read.records().filter_map(Result::ok) {
                    let name = format!("NCBI|{}", seq.desc().unwrap_or_default());
                    if let Ok("kill") = receiver.try_recv() {
                        eprintln!("aborted by main");
                        return None;
                    };
                    if let a = aligner
                        .map_seq_with(
                            name.as_str(),
                            seq.seq(),
                            options,
                        )
                        .mappings
                        .into_iter()
                        .find(|f| f.is_primary) //Should be only one primary
                        && let Some(first) = a
                        && let (
                            Ok(qseqid),
                            sseqid,
                            sseq,
                            sstart,
                            send,
                            complement,
                            status,
                            identity,
                        ) = (
                            Name::from_str(&name),
                            &first.target_name,
                            String::new(),
                            first.target_start,
                            first.target_end,
                            if first.strand == rammap::Strand::Reverse {
                                Strand::Minus
                            } else {
                                Strand::Plus
                            },
                            Status::New,
                            first.score,
                        )
                    {
                        let matche = Blastmatch::new(
                            qseqid.clone(),
                            sseqid.to_string(),
                            sseq,
                            sstart,
                            send,
                            complement,
                            status,
                            f32::from_str(identity.to_string().as_str()).ok()?,
                        );
                        aligns.push(matche);
                    }
                }
                println!("Bornes finished.");
                if aligns.is_empty() {
                    eprintln!("No bornes alignment found.");
                    None
                } else {
                    Some(aligns)
                }
            })
        });
        let threadtimeout = |bornessome: &ScopedJoinHandle<'_, Option<Vec<Blastmatch>>>| {
            thread::scope(|f| {
                let sender = Arc::clone(&sender);
                f.spawn(move || {
                    for _ in 0..TIMEOUT_IN_MN.saturating_mul(60) {
                        if bornessome.is_finished() {
                            return;
                        }
                        sleep(Duration::new(1, 0));
                    }
                    let _ = sender.send("kill");
                });
            });
        };
        println!("Waiting for blast and bornes to finish. It can take several minutes.");
        let blast = if args.lowmemory {
            println!("You have low memory, BLAST would be launched first.");
            let r = blast
                .join()
                .map_err(|_| io::Error::new(ErrorKind::BrokenPipe, "Error with blast thread"))??;
            println!("Starting minimap2 now.");
            let _ = sender.send("start"); //No need to check, it will turn into Err on receiver and kill the process
            if let Some(bornessome) = &bornes {
                threadtimeout(bornessome);
            }
            r
        } else {
            let _ = sender.send("start"); //No need to check, it will turn into Err on receiver and kill the process
            if let Some(bornessome) = &bornes {
                threadtimeout(bornessome);
            }
            blast
                .join()
                .map_err(|_| io::Error::new(ErrorKind::BrokenPipe, "Error with blast thread"))??
        };
        let bornes = bornes.map(|d| {
            d.join()
                .map_err(|_| io::Error::new(ErrorKind::BrokenPipe, "Error with bornes thread"))
                .ok()?
        });
        let _ = sender.send("kill"); // just in case, should be useless
        Ok((blast, bornes))
    })
}
/// Finds all IG/TR locus positions on the assembly; returns locus infos, BLAST matches and the IMGT release version.
pub(crate) fn locusallposition(
    species: &Species,
    args: &Args,
) -> io::Result<(Vec<LocusInfos>, Vec<Blastmatch>, String)> {
    let assembly = args
        .assembly
        .as_ref()
        .ok_or(io::Error::new(InvalidFilename, "No assembly given"))?;
    let infos = if args.nobornes || args.nointernet.is_some() {
        None
    } else {
        downloadbornes(args)
    };
    let (bornespath, referencepath, releaseversion) = match (
        infos,
        args.nointernet
            .as_ref()
            .map_or_else(
                || downloadref(true, args.cachebypass, &None),
                |e| {
                    let file = Filecrea::createfrompath(e);
                    let value = file.getfile().is_ok_and(|f| {
                        let buffer = BufReader::new(&f);
                        let fasta = fasta::Reader::from_bufread(buffer);
                        let count = fasta.records().count() > 0;
                        let buffer = BufReader::new(f);
                        let fasta = fasta::Reader::from_bufread(buffer);
                        count && fasta.records().all(|p| p.is_ok_and(|p| p.check().is_ok()))
                    });
                    if value {
                        Some((Filecrea::createfrompath(e), "Unknown".to_string()))
                    } else {
                        None
                    }
                },
            )
            .map(|(mut a, b)| {
                (
                    speciesandorphonfiltering(
                        &mut a,
                        None,
                        b.clone(),
                        species,
                        true,
                        args.cachebypass,
                    ),
                    b,
                )
            }),
    ) {
        (Some(a), Some((b, c))) => (Some(a), b?, c),
        (None, Some((b, c))) if args.nobornes => (None, b?, c),
        (None, Some((b, c))) if !args.nobornes => {
            eprintln!("Bornes could not downloaded, skipped.");
            (None, b?, c)
            /* return Err(io::Error::new(
                ErrorKind::InvalidData,
                "Bornes from IMGT cannot be downloaded",
            )); */
        }
        _ => {
            return Err(io::Error::new(
                ErrorKind::InvalidData,
                "Reference from IMGT cannot be downloaded or the file provided is invalid IMGT fasta file.",
            ));
        }
    };
    let info = threadlaunch(referencepath, assembly, args, bornespath);
    let (mut blast, mut bornes) = match info {
        Ok((a, Some(Some(b)))) => (a, Some(b)),
        Ok((a, None)) => {
            if !args.nobornes {
                eprintln!("No bornes found.");
            }
            (a, None)
        }
        Ok((_, Some(None))) => {
            return Err(io::Error::new(
                ErrorKind::BrokenPipe,
                "Bornes could not be analyzed".to_string(),
            ));
        }
        Err(a) => {
            return Err(io::Error::new(
                ErrorKind::BrokenPipe,
                format!(
                    "Blast and bornes could not be performed. Error are: {:?}",
                    a
                ),
            ));
        }
    };
    if let Some(p) = bornes.as_mut() {
        p.sort_unstable_by(|f, g| match f.getallelename().cmp(g.getallelename()) {
            Ordering::Equal => f.getidentity().total_cmp(&g.getidentity()).reverse(),
            e => e,
        });
    }
    //Filter by locus
    blast.sort_unstable();
    //retainbestmatch(&mut blast);
    blast.shrink_to_fit();
    blast.iter_mut().for_each(|p| {
        if p.sstart > p.send {
            (p.sstart, p.send, p.complement) = (
                p.send,
                p.sstart,
                if p.getstrand().isunknown() {
                    Strand::Minus
                } else {
                    p.getstrand().clone()
                },
            );
        } else if p.getstrand().isunknown() {
            p.complement = Strand::Plus;
        }
        p.setstatus();
    });
    let mut statusvec: BTreeMap<(String, usize, usize), Blast> = BTreeMap::new();
    for elem in blast.into_iter() {
        if let Some((_, b)) = statusvec.iter_mut().find(|((s, r1, r2), b)| {
            b != &&elem
                && s.as_str().eq_ignore_ascii_case(elem.sseqid.as_str())
                && checkoverlap(&(*r1..=*r2), &elem.getposrange())
        }) {
            let scoreactual = b.length * b.pident.powi(2) as usize / b.qlen;
            let newscore = elem.length * elem.pident.powi(2) as usize / elem.qlen;
            if newscore > scoreactual {
                *b = elem; //Erase all value
            }
        } else {
            statusvec.insert((elem.sseqid.clone(), elem.sstart, elem.send), elem);
        }
    }
    let mut data: Vec<Blastmatch> = statusvec.into_values().map(|v| v.into()).collect();
    //Sort by name then starting then ending position
    data.sort_unstable();
    data.dedup();
    data.shrink_to_fit();
    let range = find_global_best_range(&data, bornes.as_deref(), args).ok_or(io::Error::new(
        ErrorKind::InvalidInput,
        "No locus found after BLAST analysis",
    ));
    let infos = getassemblyreader(args)?;
    //Set to maximum length of assembly if the locus is at the end of the sequence
    let range = match range {
        Ok(mut b) => {
            for elem in b.iter_mut() {
                let max = infos
                    .index
                    .sequences()
                    .iter()
                    .find(|c| &c.name == elem.getcontig())
                    .map(|b| b.len);
                if let Some(max) = max
                    && elem.getpositionend().getzbasedpos() > max
                {
                    elem.setpositionend(Position::newfromoposition(max)) //Length is 1-based
                        .map_err(|e| io::Error::new(InvalidInput, e))?;
                }
            }
            Ok(b)
        }
        Err(a) => Err(a),
    };
    range.map(|f| (f, data, releaseversion))
}
/// Returns whether a BLAST hit covers a good amount.
pub(crate) fn is_best_match(blast: &Blast) -> bool {
    match blast.length {
        0..=30 => blast.length * 100 / blast.qlen > 85 && blast.pident >= 80.0,
        31..=100 => blast.length * 100 / blast.qlen > 75 && blast.pident >= 75.0,
        _ => blast.length * 100 / blast.qlen > 70 && blast.pident >= 70.0,
    }
}

/// Keeps only BLAST hits covering a good amount.
pub(crate) fn retainbestmatch(blast: &mut Vec<Blast>) {
    blast.retain(is_best_match);
}
/// Downloads the IMGT bornes FASTA (gzipped) into the temp dir, using a 7-day cache unless bypassed.
pub(crate) fn downloadbornes(args: &Args) -> Option<Filecrea> {
    println!("Downloading bornes sequence from IMGT");
    let mut tempfile = match fileforce(
        Path::join(&env::temp_dir(), "bornes.fasta"),
        args.cachebypass,
    ) {
        Ok(a) => a,
        Err(e) => {
            eprintln!("Cannot make borne file: {e}");
            return None;
        }
    };
    if fileneedredownload(&tempfile) {
        println!("Downloading IMGT bornes, please wait...");
        let rawfile = tempfile.setfile();
        match sendresultcompressed(&REQUESTCLIENT, BORNESLINK.as_str(), false) {
            Ok(e) if !e.trim().is_empty() => match rawfile.map(|mut f| f.write_all(e.as_bytes())) {
                Ok(Ok(_)) => {
                    println!("Success.");
                    Some(tempfile)
                }
                _ => {
                    eprintln!("Cannot write bornes in sequence.");
                    tempfile.flagtodelete();
                    None
                }
            },
            Ok(_) => {
                eprintln!("IMGT bornes data retrieval failed because no bytes were found.");
                tempfile.flagtodelete();
                None
            }
            Err(e) => {
                eprintln!("IMGT bornes data retrieval failed because: {e}.");
                tempfile.flagtodelete();
                None
            }
        }
    } else {
        println!("IMGT bornes were already downloaded, retrieving...");
        Some(tempfile)
    }
}
/// Downloads the IMGT motifs FASTA (gzipped) into the temp dir, using a 7-day cache unless bypassed.
pub(crate) fn downloadmotifs(args: &Args) -> Option<Filecrea> {
    println!("Downloading motifs sequence from IMGT");
    let tempfile = Path::join(&env::temp_dir(), "motifs.fasta");
    let file = match fileforce(&tempfile, args.cachebypass) {
        Ok(a) => a,
        Err(e) => {
            eprintln!("Cannot make reference file: {e}");
            return None;
        }
    };
    if fileneedredownload(&file) || !fileincache(file.getpath()) {
        println!("Downloading IMGT motifs, please wait...");
        match sendresultcompressed(&REQUESTCLIENT, MOTIFLINK.as_str(), false) {
            Ok(e) => {
                match file.setfile().and_then(|mut f| f.write_all(e.as_bytes())) {
                    Ok(_) => (),
                    _ => {
                        eprintln!("Cannot write refseq in sequence.");
                        return None;
                    }
                }
                println!("Success.")
            }
            Err(e) => {
                println!("IMGT motifs data retrieval failed because: {e}.");
                return None;
            }
        }
    } else {
        println!("IMGT motifs were already downloaded, retrieving...");
    };
    Some(file)
}
/// Apply or retain bornes
pub(crate) fn apply_borne(
    block: &mut BTreeSet<Blastmatch>,
    borne: &Blastmatch,
    min: &Blastmatch, // first (leftmost) hit of the block
    max: &Blastmatch, // last (rightmost) hit of the block
) {
    let range = min.sstart..=max.send;
    if range.contains(&borne.sstart) || range.contains(&borne.send) {
        // Borne falls inside the block: it marks the true locus edge, so trim the block.
        if borne.send.saturating_sub(min.sstart) < borne.sstart.saturating_sub(max.send) {
            block.retain(|p| p.sstart > borne.sstart); // borne at locus start: cut everything before/AT it
        } else {
            block.retain(|p| p.send < borne.send); // borne at locus end: cut everything after/AT it
        }
    } else if borne.sstart.abs_diff(min.sstart) <= BORNES
        || borne.sstart.abs_diff(max.send) <= BORNES
        || borne.send.abs_diff(max.send) <= BORNES
        || borne.send.abs_diff(min.sstart) <= BORNES
    {
        // Borne just outside the block: it belongs to the locus, add it (extends the margin).
        block.insert(borne.clone());
    }
}
/// Groups BLAST hits into locus blocks per contig, uses bornes to delimit them if needed (depending on IMGT rules), and returns the best [LocusInfos] per haplotype.
/// Returns [Option::None] if failing.
///
/// Groups BLAST hits per (locus, contig) into "blocks" of continuous hits:
/// a new block starts whenever the gap between two consecutive hits exceeds
/// [LOCUSSEPARATOR]. IMGT "bornes" (locus boundary sequences) are then matched to
/// the first/last hit of each block; a borne *inside* the block range trims the
/// block (`retain`), a borne just outside it is added to the block and extends
/// the locus margins by [BORNES]. Finally each block becomes one [LocusInfos] on the
/// primary haplotype, and on the alternate haplotype only if that contig is not
/// already used by the primary — the contig name decides haplotype assignment.
pub(crate) fn find_global_best_range(
    blastcheck: &[Blastmatch],
    bornes: Option<&[Blastmatch]>,
    args: &Args,
) -> Option<Vec<LocusInfos>> {
    #[allow(clippy::type_complexity)]
    let mut groups: HashMap<LocusHaplo, (String, bool, usize, usize, (bool, bool))> =
        HashMap::new();
    let blastcheck = blastcheck.to_vec();
    let mut hash = blastcheck
        .iter()
        .filter_map(|p| p.getlocusname().map(|d| (d, p)))
        .into_group_map_by(|(l, f)| (l.clone(), f.getsubject()));
    let mut bornes = bornes
        .as_ref()
        .map(|bornes| bornes.iter().into_group_map_by(|f| f.getsubject()));
    if let Some(p) = &mut bornes {
        p.values_mut().for_each(|d| d.sort_unstable());
    }
    hash.iter_mut().for_each(|(_, v)| {
        v.sort_unstable_by(|(_, a), (_, b)| match a.getsubject().cmp(b.getsubject()) {
            Ordering::Equal => match a.getpos().0.cmp(&b.getpos().0) {
                Ordering::Equal => a.getpos().1.cmp(&b.getpos().1).reverse(),
                ord => ord,
            },
            ord => ord,
        })
    });
    #[allow(clippy::type_complexity)]
    let mut locusborne: HashMap<
        (Locus, String, u32),
        (
            std::collections::BTreeSet<Blastmatch>,
            (Option<Blastmatch>, Option<Blastmatch>),
        ),
    > = HashMap::new();
    // Hashmap is sorted afterwards
    #[allow(clippy::iter_over_hash_type)]
    for ((loci, subject), data) in hash.iter() {
        let mut block_id = 0;
        let mut prev_end: Option<usize> = None;
        for (_, elem) in data {
            let starts_new_block = match prev_end {
                Some(pe) => {
                    std::cmp::max(pe, elem.sstart).abs_diff(std::cmp::min(pe, elem.sstart))
                        > LOCUSSEPARATOR
                }
                None => true,
            };
            if starts_new_block {
                block_id += 1;
            }
            prev_end = Some(std::cmp::max(elem.sstart, elem.send));
            locusborne
                .entry((loci.clone(), subject.to_string(), block_id))
                .or_insert_with(|| (BTreeSet::new(), (None, None)))
                .0
                .insert((*elem).clone());
        }
    }
    if let Some(borneblast) = bornes {
        // Hashmap is sorted afterwards
        #[allow(clippy::iter_over_hash_type)]
        for (key, (val, (bornefirst, bornesecond))) in locusborne.iter_mut() {
            let itera = val.clone();
            let (loc, min, max) = match (key, itera.iter().min(), itera.iter().max()) {
                (c, Some(a), Some(b)) => (c, a, b),
                _ => continue,
            };
            let mut raw = borneblast
                .iter()
                .filter(|(key, _)| **key == loc.1.as_str())
                .flat_map(|(_, hit)| hit.iter());
            let findfirstborne = raw.find(|borne| {
                borne.send.abs_diff(min.sstart) <= LOCUSSEPARATOR
                    || borne.sstart.abs_diff(min.sstart) <= LOCUSSEPARATOR
                // || val.send.abs_diff(max.send) <= LOCUSSEPARATOR
                //|| val.send.abs_diff(min.sstart) <= LOCUSSEPARATOR
            });
            let findsecondborne = raw.find(|borne| {
                findfirstborne.is_none_or(|f| f.getallelename() != borne.getallelename()) //Do not take the same borne twice
                    //&& (val.sstart.abs_diff(min.sstart) <= LOCUSSEPARATOR
                    //    || val.sstart.abs_diff(max.send) <= LOCUSSEPARATOR
                        && (borne.send.abs_diff(max.send) <= LOCUSSEPARATOR
                        || borne.sstart.abs_diff(max.send) <= LOCUSSEPARATOR)
            });
            if let Some(b) = findfirstborne {
                *bornefirst = Some((*b).clone());
                apply_borne(val, b, min, max);
            }
            if let Some(b) = findsecondborne {
                *bornesecond = Some((*b).clone());
                apply_borne(val, b, min, max);
            }
        }
    }
    if locusborne.is_empty() {
        eprintln!("Cannot find any locus, aborting.");
        return None;
    }
    let real = locusborne.into_iter().sorted_unstable_by(
        |((al, ass, _), (av, _)), ((bl, bs, _), (bv, _))| match al.cmp(bl) {
            Ordering::Equal => match av.iter().count().cmp(&bv.iter().count()) {
                Ordering::Equal => ass.cmp(bs),
                ord2 => ord2.reverse(),
            },
            ord => ord,
        },
    );
    let bornesscript = |bornes: (Option<Blastmatch>, Option<Blastmatch>),
                        locus: &LocusHaplo,
                        bornestoprint: &mut Vec<Blastmatch>| {
        let addlocustoname = |name: &mut Blastmatch| {
            name.qseqid.gene = format!("{}_{}", name.qseqid.gene, locus);
        };
        match bornes {
            (Some(mut first), Some(mut second)) => {
                addlocustoname(&mut first);
                bornestoprint.push(first);
                addlocustoname(&mut second);
                bornestoprint.push(second);
                (true, true)
            }
            (Some(mut first), None) => {
                addlocustoname(&mut first);
                bornestoprint.push(first);
                (true, false)
            }
            (None, Some(mut second)) => {
                addlocustoname(&mut second);
                bornestoprint.push(second);
                (false, true)
            }
            (None, None) => (false, false),
        }
    };
    let mut bornestoprint = Vec::new();
    let mut insertion = |blast: &BTreeSet<Blastmatch>,
                         bornes: &(Option<Blastmatch>, Option<Blastmatch>),
                         subject: String,
                         loc: &LocusHaplo| {
        let (min, max) = match (blast.first(), blast.last()) {
            (Some(a), Some(b)) => (min(a.sstart, a.send), max(b.sstart, b.send)),
            _ => unreachable!("vec is not empty"),
        };
        let hasbornes = bornesscript(bornes.clone(), loc, &mut bornestoprint);
        let split = blast.iter().into_group_map_by(|f| &f.complement);
        let complement = split
            .get(&Strand::Minus)
            .map_or(0, |s| s.iter().filter(|a| a.isacgene()).count())
            > split
                .get(&Strand::Plus)
                .map_or(0, |s| s.iter().filter(|a| a.isacgene()).count());
        (subject, complement, min, max, hasbornes)
    };
    for ((loci, subject, _), (blast, bornes)) in real {
        let primaryhap = LocusHaplo::new(loci.clone(), Haplotype::Primary);
        let secondhap = LocusHaplo::new(loci.clone(), Haplotype::Alternate);
        groups
            .entry(primaryhap.clone())
            .or_insert_with_key(|key| insertion(&blast, &bornes, subject.clone(), key));
        if let Some((name, ..)) = groups.get(&primaryhap)
            && name.eq_ignore_ascii_case(&subject)
        {
            continue; //Do not have primary and alternate with the same contig name
        }
        groups
            .entry(secondhap.clone())
            .or_insert_with_key(|key| insertion(&blast, &bornes, subject.to_string(), key));
    }
    let mut loc: Vec<LocusInfos> = groups
        .into_iter()
        .map(|(haplo, (sseq, complement, start, end, hasbornes))| {
            LocusInfos::newfromlocushap(
                haplo,
                sseq,
                Position::newfromoposition(
                    start
                        .checked_sub(if hasbornes.0 { 0 } else { BORNES })
                        .unwrap_or(1)
                        .try_into()
                        .unwrap_or(1),
                ),
                Position::newfromoposition(
                    end.checked_add(if hasbornes.1 { 0 } else { BORNES })
                        .unwrap_or(1)
                        .try_into()
                        .unwrap_or(1),
                ),
                if complement {
                    Strand::Minus
                } else {
                    Strand::Plus
                },
            )
        })
        .collect();
    bornestoprint.sort_unstable();
    if let Err(e) = printpotentialbornes(&bornestoprint, args) {
        eprintln!("Cannot print bornes. Error is {e}");
    }
    loc.sort_unstable();
    Some(loc)
}
/// Downloads a URL as text with a progress bar; `head=true` only checks reachability.
pub(crate) fn sendresult(
    request: &reqwest::blocking::Client,
    url: &str,
    head: bool,
) -> Result<String, String> {
    let req = if head {
        request.head(url).send()
    } else {
        request.get(url).send()
    };
    match req {
        Ok(e) => {
            if e.status() == StatusCode::OK {
                if head {
                    return Ok(String::new());
                }
                let total_size = match (
                    e.content_length(),
                    e.headers().get(header::CONTENT_LENGTH).map(|a| {
                        a.to_str()
                            .map_err(|_| "Error reading headers".to_string())
                            .map(|a| a.parse::<u64>())
                            .map_err(|_| "Error reading headers".to_string())
                    }),
                ) {
                    (Some(a), _) => a,
                    (_, Some(Ok(Ok(b)))) => b,
                    _ => 0,
                };
                let stream = e.text().map_err(|e| e.to_string())?;
                let mut downloaded = 0;
                // Read the stream in chunks
                let d = Cursor::new(&stream);
                let reader = BufReader::new(d);
                let mut buffer = vec![0; 1024]; // 1KB buffer
                let mut pb = getprogressbar(total_size, reader).map_err(|e| e.to_string())?;
                while let Ok(n) = pb.read(&mut buffer) {
                    if n == 0 {
                        break;
                    } // End of stream
                    let new = min(downloaded + (n as u64), total_size);
                    downloaded = new;
                }
                pb.progress_bar.finish_with_message("Finished");
                Ok(stream)
            } else {
                Err(format!("Error getting URL. Code is {}", e.status()))
            }
        }
        Err(e) if e.is_timeout() => Err(format!("Error getting URL (timeout): {e}").to_string()),
        Err(e) if e.is_connect() => {
            Err(format!("Error getting URL (internet down?): {e}").to_string())
        }
        Err(e) => Err(format!("Error getting URL: {e}").to_string()),
    }
}
/// Downloads a gzip-compressed URL, decompresses it and returns the decoded text with a progress bar.
pub(crate) fn sendresultcompressed(
    request: &reqwest::blocking::Client,
    url: &str,
    head: bool,
) -> Result<String, String> {
    let req = if head {
        request.head(url).send()
    } else {
        request.get(url).send()
    };
    match req {
        Ok(e) => {
            if e.status() == StatusCode::OK {
                if head {
                    return Ok(String::new());
                }
                let mut buf = Vec::new();
                let (contentlength, headers) = (e.content_length(), e.headers().clone());
                let stream = e.bytes().map_err(|e| e.to_string())?;
                let total_size = match (
                    contentlength,
                    headers.get(header::CONTENT_LENGTH).map(|a| {
                        a.to_str()
                            .map_err(|_| "Error reading headers".to_string())
                            .map(|a| a.parse::<u64>())
                            .map_err(|_| "Error reading headers".to_string())
                    }),
                    stream.len(),
                ) {
                    (Some(a), ..) => a,
                    (_, Some(Ok(Ok(b))), _) => b,
                    (.., c) if let Ok(s) = c.try_into() => s,
                    _ => 0,
                };
                let mut downloaded = 0;
                // Read the stream in chunks
                let d = Cursor::new(stream);
                let reader = BufReader::new(d);
                let mut pb = getprogressbar(total_size, reader).map_err(|e| e.to_string())?;
                let mut buffer = vec![0; 2048]; // 2KB buffer
                while let Ok(n) = pb.read(&mut buffer) {
                    if n == 0 {
                        break;
                    } // End of stream
                    buf.extend(&buffer[0..n]);
                    let new = min(downloaded + (n as u64), total_size);
                    downloaded = new;
                }
                // Decode the buffer (assuming it's a gzip stream)
                let mut decoder = flate2::read::GzDecoder::new(buf.as_slice());
                let mut string = String::new();
                if decoder.read_to_string(&mut string).is_err() {
                    return Err("Cannot decrypt data".to_string());
                }

                if string.trim().is_empty() {
                    return Err("Cannot decrypt motifs, empty data.".to_string());
                }
                pb.progress_bar.finish_with_message("Finished");
                string.shrink_to_fit();
                Ok(string)
            } else {
                Err(format!("Error getting URL. Code is {}", e.status()))
            }
        }
        Err(e) if e.is_timeout() => Err(format!("Error getting URL (timeout): {e}").to_string()),
        Err(e) if e.is_connect() => {
            Err(format!("Error getting URL (internet down?): {e}").to_string())
        }
        Err(e) => Err(format!("Error getting URL: {e}").to_string()),
    }
}
/// Create Filecrea temp if force else use permanent position
pub(crate) fn fileforce<T: AsRef<Path>>(path: T, force: bool) -> io::Result<Filecrea> {
    if force {
        Filecrea::createtemp(None::<PathBuf>, None)
    } else {
        Ok(Filecrea::createfrompath(path.as_ref()))
    }
}
/// Check file was downloaded correctly
fn fileneedredownload(tempfile: &Filecrea) -> bool {
    !tempfile.getpath().is_file()
        || tempfile.istemp()
        || tempfile.getfile().ok().is_none_or(|mut b| {
            let mut buf = [0; 1]; //Could not read at least 1 byte
            b.read_exact(&mut buf).is_err()
        })
}
/// Downloads the IMGT/GENE-DB reference FASTA for the requested (or latest) release, using a cache unless bypassed.
pub(crate) fn downloadref(
    allowdownload: bool,
    force: bool,
    releaseversion: &Option<String>,
) -> Option<(Filecrea, String)> {
    let releaseversion = if let Some(r) = releaseversion {
        r.to_string()
    } else {
        println!("Checking reference sequence from IMGT/GENE-DB");
        match sendresult(&REQUESTCLIENT, RELEASELINK.as_str(), false) {
            Ok(e) => e,
            Err(e) => {
                println!("Release fetched failed because: {e}");
                return None;
            }
        }
    };
    if !allowdownload {
        return Some((
            Filecrea::createtemp(None::<PathBuf>, None).ok()?,
            releaseversion,
        ));
    };
    println!("Release version is {}", releaseversion);
    let mut tempfile = match fileforce(
        Path::join(&env::temp_dir(), format!("refseq{}.fasta", releaseversion)),
        force,
    ) {
        Ok(a) => a,
        Err(e) => {
            eprintln!("Cannot make reference file: {e}");
            return None;
        }
    };
    if fileneedredownload(&tempfile) {
        println!(
            "Downloading IMGT/GENE-DB release {}, please wait...",
            releaseversion
        );
        match sendresult(&REQUESTCLIENT, VQUESTLINK.as_str(), false) {
            Ok(e) if !e.trim().is_empty() => {
                match tempfile.setfile().map(|mut f| f.write_all(e.as_bytes())) {
                    Ok(Ok(_)) => (),
                    Err(e) | Ok(Err(e)) => {
                        eprintln!("Cannot write refseq in sequence. Error is {e}.");
                        return None;
                    }
                }
                println!("Success.")
            }
            Ok(_) => {
                println!("IMGT/GENE-DB data retrieval failed because no data was extracted.");
                tempfile.flagtodelete();
                return None;
            }
            Err(e) => {
                println!("IMGT/GENE-DB data retrieval failed because: {e}.");
                tempfile.flagtodelete();
                return None;
            }
        }
    } else {
        println!(
            "Release {} was already downloaded, retrieving...",
            releaseversion
        );
    };
    Some((tempfile, releaseversion))
}
