//! # IMGT/StatAssembly struct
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
//! Core data structures of IMGT/StatAssembly.
//! Defines the CLI arguments, locus/position/strand types, BLAST result types,
//! status enums, file wrapper (`Filecrea`) and the traits shared across modules.
//!

use crate::submissions::{
    REQUESTCLIENT, VQUESTLINK, getchromosomefromblast, getlabelfromblast, getpositionfromblast,
    getspeciesfromncbi,
};
use crate::{
    ALERTPERC, DELIMITERFASTA, EMAIL, MATCHREADS, MIN_PHREDSCORE, MIN_READLENGTH, SOFTCLIPRATIO,
    WARNINGPERC, geneisokay, getassemblyreader, locusisokay,
};
use bio::io::fasta;
use clap::{Parser, ValueEnum, crate_authors};
use extended_htslib::bam::IndexedReader;
use indicatif::ProgressBar;
use itertools::Itertools;
use num_traits::{CheckedAdd, CheckedSub, SaturatingAdd, SaturatingSub};
use plotters::backend::{BitMapBackend, DrawingBackend, SVGBackend};
use plotters::coord::Shift;
use plotters::drawing::DrawingArea;
use regex::regex;
use serde::ser::SerializeStruct;
use serde::{Deserialize, Serialize, de};
use serde_with::serde_as;
use std::cmp::Ordering::{self, Equal};
use std::collections::BTreeMap;
use std::io::ErrorKind::{self, InvalidInput};
use std::num::NonZero;
use std::ops::{Add, Not, RangeInclusive, Sub};
use std::path::Path;
use std::str::FromStr;
use std::{borrow::Cow, fmt::Display, fs::File, hash::Hash, io, path::PathBuf};
use std::{env, fs};
use strum_macros::EnumIter;
use tempfile::NamedTempFile;
#[derive(Parser, Debug)]
#[clap(
    author = crate_authors!("\n"),
    before_help = "This script analyzes BAM files coming from reads assembled on an assembly to assess IG/TR loci quality in a standard way.", //\nYou can also submit new sequences to IMGT.",
    after_help = format!("This code was made by IMGT (the international ImMunoGeneTics information system) under {} license.",env!("CARGO_PKG_LICENSE")),
    arg_required_else_help=true,
    display_name="IMGT/StatAssembly",
    help_template = "\
    {name} {version}
    Authors: {author-section}
    {before-help}

    {usage-heading} {usage}

    {all-args}{after-help}
    "
)]
#[command(version, author, about, long_about = None)]
pub(crate) struct Args {
    /// Input BAM file (BAM-sorted and indexed file)
    #[arg(short, long, required_if_eq_any=[("command","analyze"),("command","full")])]
    pub(crate) file: Option<PathBuf>,
    /// Index BAM file if not default
    #[arg(short, long)]
    pub(crate) index: Option<PathBuf>,
    ///CSV containing locus infos. See example file for blueprint. If unset, will try all loci on both haplotypes
    #[arg(short, long)]
    pub(crate) locuspos: Option<PathBuf>,
    /// Minimal number of reads (included) to declare a break in coverage
    #[arg(short, long, default_value_t = 3)]
    pub(crate) breaks: u32,
    /// Coverage to calculate on CSV
    #[arg(short, long, default_value_t = NonZero::new(10).unwrap())]
    pub(crate) coverage: NonZero<u32>,
    /// Minimum number of match reads (included) for a valid position (else warning)
    #[arg(long, default_value_t = MATCHREADS)]
    pub(crate) minreads: u32,
    /// Percent warning position for mismatch reads (included)
    #[arg(long, default_value_t = WARNINGPERC, value_parser=less_than_100)]
    pub(crate) percentwarning: u8,
    /// Percent alerting position for mismatch reads (included)
    #[arg(long, default_value_t = ALERTPERC, value_parser=less_than_100)]
    pub(crate) percentalerting: u8,
    /// Force cigar even if no =. Some functionalities would be disabled
    #[arg(long)]
    pub(crate) force: bool,
    /// Disable new version verification
    #[arg(long)]
    pub(crate) noversioncheck: bool,
    /// If the BAM file is truncated, length of the overall extracted sequence (default: 0 meaning full length). This analysis takes between 2 and 5 minutes.
    #[arg(long, default_value_t = 0)]
    pub(crate) extractedlength: u64,
    /// Params file if not default. Else retrieve the saved one from outputdir else will be calculated at startup (2-5 minutes).
    #[arg(long)]
    pub(crate) paramsfile: Option<PathBuf>,
    /// Accept huge region (more than 10 Mb)
    #[arg(long)]
    pub(crate) hugeregion: bool,
    /// Number of threads to decrypt bgzf files (0 for number of available threads up to 12)
    #[arg(long, default_value_t = 0)]
    pub(crate) threads: usize,
    /// Only strand-specific alignments to reference
    #[arg(long)]
    pub(crate) forward: bool,
    /// Assembly fasta file (fasta file not compressed). Required to find locus position
    #[arg(long, short = 'a', required_if_eq("command", "find"))]
    pub(crate) assembly: Option<PathBuf>,
    /// Assembly Index file if not default
    #[arg(long, short = 'j')]
    pub(crate) assemblyindex: Option<PathBuf>,

    /// Query full quality PHRED score (script will be longer to execute)
    #[arg(long)]
    pub(crate) fullquality: bool,
    /// Calculate total reads mismatch
    #[arg(long, short = 't')]
    pub(crate) totalread: bool,
    /// Size of legend axis (default 13)
    #[arg(long, default_value_t = NonZero::new(13).unwrap())]
    pub(crate) fontlegendsize: NonZero<u32>,
    /// No legend on graphs
    #[arg(long)]
    pub(crate) nolegend: bool,
    /// Split sequences (one per haplotype/loci instead of a big one)
    #[arg(long)]
    pub(crate) splitfasta: bool,
    /// Get supplementary and secondary alignments on gene graphs as well
    #[arg(long)]
    pub(crate) allreads: bool,
    /// Save as SVG images (create big images)
    #[arg(long)]
    pub(crate) svg: bool,
    ///Species name (must match NCBI taxonomy aka scientific name, common name or taxon ID), used for filenames and BLAST.
    #[arg(short, long)]
    pub(crate) species: String,
    ///Gene location (csv file). See example file for blueprint.
    #[arg(short, long)]
    pub(crate) geneloc: Option<PathBuf>,
    ///Output directory (created or overwritten)
    #[arg(short, long)]
    pub(crate) outdir: PathBuf,
    ///Output light BAM for submission, you can provide the argument without any value, it would default to outdir/outlight.bam.
    #[arg(short = 'z', long, num_args=0..=1,require_equals=true,default_missing_value="default")]
    pub(crate) outlightbam: Option<PathBuf>,
    /// Output pileup in outdir
    #[cfg(feature = "pileup")]
    #[arg(short = 'p', long)]
    pub(crate) pileup: bool,
    ///Haploid status (only if locuspos is not set)
    #[arg(long, short = 'H', alias = "hap", conflicts_with = "locuspos")]
    pub(crate) haploid: bool,
    /// Do not ask to submit to IMGT
    #[arg(long)]
    pub(crate) nosubmit: bool,
    /// Do not use cache files
    #[arg(long)]
    pub(crate) cachebypass: bool,
    /// Automatic token to submit
    #[arg(long, value_parser=checktoken, conflicts_with = "nosubmit")]
    pub(crate) mytoken: Option<String>,
    /// Do not use bornes to delimitate locus all position
    #[arg(long, conflicts_with = "locuspos")]
    pub(crate) nobornes: bool,
    /// Command
    #[arg(value_enum)]
    pub(crate) command: Command,
    /// Do one analysis after the other; if low memory
    #[arg(long)]
    pub(crate) lowmemory: bool,
    #[arg(long, short = 'N', help = format!("No internet, providing the release for genes accessible from IMGT: {}",VQUESTLINK.as_str()))]
    pub(crate) nointernet: Option<PathBuf>,
    /// Provide email for NCBI APIs
    #[arg(long, short = 'e', default_value = EMAIL)]
    pub(crate) email: Email,
}
/// Set position and strand
pub(crate) trait Positionstrand {
    /// Get strand
    fn getstrand(&self) -> &Strand;
    /// Get position start
    fn getpositionstart(&self) -> &Position;
    /// Get position end
    fn getpositionend(&self) -> &Position;
    /// Set position start
    fn setpositionstart(&mut self, start: Position) -> Result<()>;
    /// Set position end
    fn setpositionend(&mut self, end: Position) -> Result<()>;
    /// Set strand
    fn setstrand(&mut self, strand: Strand);
    /// Get correct strand if start lower than end
    fn getcorrectstrand(&mut self) {
        let val = match self.getstrand() {
            Strand::Unknown if self.getpositionstart() > self.getpositionend() => {
                let (start, end) = (*self.getpositionend(), *self.getpositionstart());
                self.setpositionstart(Position::default())
                    .unwrap_or_else(|_| unreachable!("Position is 0"));
                self.setpositionend(end)
                    .unwrap_or_else(|_| unreachable!("Position set incorrect."));
                self.setpositionstart(start)
                    .unwrap_or_else(|_| unreachable!("Position set incorrect."));
                Strand::Minus
            }
            Strand::Unknown => Strand::Plus,
            e => e.clone(),
        };
        self.setstrand(val);
    }
}
/// Allow to manipulate tempfile and plain files and ensure remove of temp file when dropped.
pub(crate) struct Filecrea {
    file: Filechoice,
    delete: bool,
}
/// Email
#[derive(Clone, Debug)]
pub(crate) struct Email(String);
impl FromStr for Email {
    type Err = io::Error;
    fn from_str(s: &str) -> std::prelude::v1::Result<Self, Self::Err> {
        Self::new(s)
    }
}
impl Email {
    pub(crate) fn new<T: AsRef<str>>(email: T) -> io::Result<Self> {
        let regexp = regex!("^[a-zA-Z0-9._%+-]+@[a-zA-Z0-9.-]+\\.[a-zA-Z]{2,}$");
        if regexp.is_match(email.as_ref().trim()) {
            Ok(Email(email.as_ref().trim().to_string()))
        } else {
            Err(io::Error::new(InvalidInput, "Invalid email"))
        }
    }
    pub(crate) fn getemail(&'_ self) -> Cow<'_, str> {
        Cow::Borrowed(&self.0)
    }
}
/// Private enum for Filecreation
enum Filechoice {
    /// Should not rely on the path, that will be deleted on drop
    Temp(NamedTempFile),
    Plain(PathBuf),
}
/// Drawing area
pub(crate) enum Backend<'a> {
    Svg(DrawingArea<SVGBackend<'a>, Shift>),
    Png(DrawingArea<BitMapBackend<'a>, Shift>),
}
impl<'a> Backend<'a> {
    /// Returns the SVG drawing area, if this backend is SVG.
    pub(crate) fn getsvg(self) -> Option<DrawingArea<SVGBackend<'a>, Shift>> {
        match self {
            Self::Svg(a) => Some(a),
            _ => None,
        }
    }
    /// Returns the PNG drawing area, if this backend is PNG.
    pub(crate) fn getpng(self) -> Option<DrawingArea<BitMapBackend<'a>, Shift>> {
        match self {
            Self::Png(a) => Some(a),
            _ => None,
        }
    }
    /// Returns whether the backend is SVG.
    pub(crate) fn issvg(&self) -> bool {
        matches!(self, Self::Svg(_))
    }
    #[allow(unused)]
    /// Returns whether the backend is PNG.
    pub(crate) fn ispng(&self) -> bool {
        matches!(self, Self::Png(_))
    }
}
/// List of the images to draw (one for each type and one for top/bottom)
pub(crate) struct DrawingImage<'a, T, E>
where
    T: DrawingBackend,
    E: DrawingBackend,
{
    pub(crate) mainsvgtop: Option<DrawingArea<T, Shift>>,
    pub(crate) mainpngtop: Option<DrawingArea<E, Shift>>,
    pub(crate) mainsvgbottom: Option<DrawingArea<T, Shift>>,
    pub(crate) mainpngbottom: Option<DrawingArea<E, Shift>>,
    pub(crate) readresulttop: Option<Backend<'a>>,
    pub(crate) readresultbottom: Option<Backend<'a>>,
    pub(crate) mismatchtop: Option<Backend<'a>>,
    pub(crate) mismatchbottom: Option<Backend<'a>>,
}
impl<'a, T, E> DrawingImage<'a, T, E>
where
    T: DrawingBackend,
    E: DrawingBackend,
{
    /// Force ownership because won't work after present once in Svg
    pub(crate) fn makeimage(self) -> Result<(), String> {
        match (
            self.mainsvgbottom,
            self.mainsvgtop,
            self.mainpngtop,
            self.mainpngbottom,
        ) {
            (Some(a), Some(b), ..) => a
                .present()
                .and_then(|_| b.present())
                .map_err(|d| d.to_string()),
            (.., Some(a), Some(b)) => a
                .present()
                .and_then(|_| b.present())
                .map_err(|d| d.to_string()),
            _ => Err("Invalid graph root to draw".to_string()),
        }
    }
    /// Splits off the top drawing areas (read result + mismatch) and returns the rest.
    pub(crate) fn gettop(
        self,
    ) -> (
        Option<Backend<'a>>,
        Option<Backend<'a>>,
        DrawingImage<'a, T, E>,
    ) {
        (
            self.readresulttop,
            self.mismatchtop,
            DrawingImage {
                readresulttop: None,
                mismatchtop: None,
                ..self
            },
        )
    }
    /// Splits off the bottom drawing areas (read result + mismatch) and returns the rest.
    pub(crate) fn getbottom(
        self,
    ) -> (
        Option<Backend<'a>>,
        Option<Backend<'a>>,
        DrawingImage<'a, T, E>,
    ) {
        (
            self.readresultbottom,
            self.mismatchbottom,
            DrawingImage {
                readresultbottom: None,
                mismatchbottom: None,
                ..self
            },
        )
    }
}
impl Filecrea {
    /// Returns the underlying path of the file.
    pub(crate) fn getpath(&self) -> &Path {
        match &self.file {
            Filechoice::Temp(a) => a.path(),
            Filechoice::Plain(b) => b.as_path(),
        }
    }
    /// Open the file (fails if does not exist)
    pub(crate) fn getfile(&self) -> io::Result<File> {
        let a = self.getpath();
        File::open(a)
    }
    ///Truncate or write the file
    pub(crate) fn setfile(&self) -> io::Result<File> {
        let a = self.getpath();
        File::create(a)
    }
    #[allow(unused)]
    /// Marks the file to be deleted on drop.
    pub(crate) fn flagtodelete(&mut self) {
        self.delete = true;
    }
    #[allow(unused)]
    /// Does not work for temp files (panicking)
    pub(crate) fn keep(&mut self) {
        if self.istemp() {
            unimplemented!("Temp files cannot be kept.");
        }
        self.delete = false;
    }
    #[allow(unused)]
    /// NOOP for permanent files
    pub(crate) fn keeptemp(mut self) -> io::Result<Self> {
        if self.istemp() {
            let path = self.getpath().to_path_buf();
            let file = std::mem::replace(&mut self.file, Filechoice::Plain(path));
            let filechoice = if let Filechoice::Temp(a) = file {
                a
            } else {
                unreachable!("Is a temp file")
            };
            filechoice.keep()?;
            Ok(self)
        } else {
            Ok(self)
        }
    }
    #[allow(unused)]
    /// Converts a temporary file into a permanent file at the same path.
    pub(crate) fn transformtempintofile(mut self) -> Option<Self> {
        let file = std::mem::replace(&mut self.file, Filechoice::Temp(NamedTempFile::new().ok()?));
        if let Filechoice::Temp(e) = file {
            Some(Self::createfrompath(e.keep().ok()?.1))
        } else {
            None
        }
    }
    #[allow(unused)]
    /// Returns whether this is a temporary file.
    pub(crate) fn istemp(&self) -> bool {
        matches!(self.file, Filechoice::Temp(_))
    }
    // Origin or/and suffix
    /// Creates a new temporary file, optionally in a given directory and/or with a given suffix.
    pub(crate) fn createtemp<T>(origin: Option<T>, suffix: Option<T>) -> io::Result<Self>
    where
        T: AsRef<Path>,
    {
        let file = match (origin, suffix) {
            (Some(d), Some(s)) => NamedTempFile::with_suffix_in(s.as_ref(), d),
            (Some(d), None) => NamedTempFile::new_in(d),
            (None, Some(s)) => NamedTempFile::with_suffix(s.as_ref()),
            (None, None) => NamedTempFile::new(),
        }?;
        Ok(Self {
            file: Filechoice::Temp(file),
            delete: true,
        })
    }
    /// Wraps an existing path as a plain (non-temporary) file.
    pub(crate) fn createfrompath<T>(path: T) -> Self
    where
        T: Into<PathBuf>,
    {
        Self {
            file: Filechoice::Plain(path.into()),
            delete: false,
        }
    }
}
impl From<PathBuf> for Filecrea {
    /// Converts a value of another type into this type.
    fn from(value: PathBuf) -> Self {
        Self {
            file: Filechoice::Plain(value),
            delete: false,
        }
    }
}
impl From<NamedTempFile<File>> for Filecrea {
    /// Converts a value of another type into this type.
    fn from(value: NamedTempFile<File>) -> Self {
        Self {
            file: Filechoice::Temp(value),
            delete: true,
        }
    }
}
impl Drop for Filecrea {
    /// Performs cleanup when the value is dropped.
    fn drop(&mut self) {
        //Remove file if not already deleted on drop
        match (&self.file, self.delete) {
            (Filechoice::Plain(_), false) => (),
            (Filechoice::Temp(e), _) => {
                //e.close(); Cannot be used because we have mut
                // Should be removed by the drop anyway but confirmed here
                let _ = fs::remove_file(e);
                //let _ = e.close();
            }
            (Filechoice::Plain(e), true) => {
                let _ = fs::remove_file(e);
            }
        }
    }
}
impl From<Filecrea> for PathBuf {
    /// Converts a value of another type into this type.
    fn from(value: Filecrea) -> Self {
        value.getpath().to_path_buf()
    }
}
/// Name of the githubtag (need for parsing)
#[derive(Debug, Deserialize)]
pub(crate) struct GithubTag {
    pub(crate) r#ref: String,
}
#[derive(Default, Debug, Clone, PartialEq, Eq, ValueEnum)]
pub(crate) enum Command {
    Find,
    Analyze,
    #[default]
    Full,
}
/// Validates an IMGT submission token (24 ASCII alphanumeric characters); used as a clap value parser.
pub(crate) fn checktoken(s: &str) -> Result<String, String> {
    let s = s.trim();
    if !s.is_ascii() || s.len() != 24 || !s.chars().any(|p| p.is_ascii_alphanumeric()) {
        Err(String::from(
            "Invalid token, please remove it to process or verify its value.",
        ))
    } else {
        Ok(String::from(s))
    }
}
/// Parses a `u8` and checks it lies within 0..=100; used as a clap value parser.
pub(crate) fn less_than_100(s: &str) -> Result<u8, String> {
    match s.parse::<u8>() {
        Ok(s) if (0..=100).contains(&s) => Ok(s),
        _ => Err(String::from("Bad number, must be greater than 0.")),
    }
}
/// Locus and haplotype
#[derive(Clone, Debug, PartialEq, Eq, Hash)]
pub(crate) struct LocusHaplo {
    pub(crate) locus: Locus,
    pub(crate) haplo: Haplotype,
}
impl PartialOrd for LocusHaplo {
    /// Returns the partial ordering of this value with another, if any.
    fn partial_cmp(&self, other: &Self) -> Option<Ordering> {
        Some(self.cmp(other))
    }
}
impl Ord for LocusHaplo {
    /// Compares this value with another for total ordering.
    fn cmp(&self, other: &Self) -> Ordering {
        if self.eq(other) {
            return Equal;
        }
        match self.getlocus().cmp(other.getlocus()) {
            Ordering::Equal => self.haplo.cmp(&other.haplo),
            ord => ord,
        }
    }
}
impl Serialize for LocusHaplo {
    /// Serializes the value with the given serializer.
    fn serialize<S>(&self, serializer: S) -> Result<S::Ok, S::Error>
    where
        S: serde::Serializer,
    {
        serializer.serialize_str(&format!("{}", self))
    }
}
impl<'de> Deserialize<'de> for LocusHaplo {
    /// Deserializes a value of this type from the given deserializer.
    fn deserialize<D>(deserializer: D) -> Result<Self, D::Error>
    where
        D: de::Deserializer<'de>,
    {
        let val: &str = serde::Deserialize::deserialize(deserializer)?;
        match val.split_once(' ') {
            Some((a, b)) => {
                let i = b.chars().filter(|p| p.is_alphabetic());
                let s: String = i.into_iter().collect();
                match (Locus::from_str(a), Haplotype::from_str(&s)) {
                    (Ok(a), Ok(b)) => Ok(Self::new(a, b)),
                    _ => Err(serde::de::Error::custom("Invalid haplotype or locus")),
                }
            }
            None => Err(serde::de::Error::custom("Invalid haplotype or locus")),
        }
    }
}
impl From<LocusInfos> for LocusHaplo {
    /// Converts a value of another type into this type.
    fn from(value: LocusInfos) -> Self {
        value.locusinfo
    }
}
impl LocusHaplo {
    #[allow(unused)]
    /// Returns the locus of the pair.
    fn getlocus(&self) -> &Locus {
        &self.locus
    }
    #[allow(unused)]
    /// Returns the haplotype of the pair.
    fn gethaplo(&self) -> &Haplotype {
        &self.haplo
    }
}
impl Display for LocusHaplo {
    /// Formats the value for display.
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        write!(f, "{} ({})", self.getlocus(), self.haplo)
    }
}
impl LocusHaplo {
    /// Creates a new instance.
    pub(crate) fn new(locus: Locus, haplo: Haplotype) -> Self {
        Self { locus, haplo }
    }
}
/// Different kind of locus (IGI is not set yet)
#[derive(Clone, Debug, PartialEq, Eq, PartialOrd, Ord, Deserialize, Serialize, Hash, EnumIter)]
#[allow(clippy::upper_case_acronyms)]
pub(crate) enum Locus {
    IGH,
    IGK,
    IGL,
    TRA,
    TRB,
    TRG,
}
impl Locus {
    /// Replaces spaces, slashes and commas with safe characters so the string can be used in filenames.
    pub(crate) fn safestring(&self) -> Cow<'_, str> {
        safestring(self.to_string())
    }
}
/// Replaces spaces, slashes and commas with safe characters so the string can be used in filenames.
pub(crate) fn safestring<'a, T>(val: T) -> Cow<'a, str>
where
    T: Into<Cow<'a, str>>,
{
    Cow::Owned(
        val.into()
            .replace(" ", "_")
            .replace("/", "-")
            .replace(",", "_"),
    )
}
/// Level of BLAST allowed by BLAST
#[derive(Clone, Debug, PartialEq, PartialOrd, Ord, Default, Eq, Hash)]
pub(crate) enum Blastlevel {
    Megablast,
    #[default]
    Normal,
    #[allow(unused)]
    Minimum,
}
impl Blastlevel {
    /// Word size
    pub(crate) fn as_word_size(&self) -> usize {
        match self {
            Blastlevel::Megablast => 28,
            Blastlevel::Normal => 15,
            Blastlevel::Minimum => 11,
        }
    }
    /// Number of matches
    pub(crate) fn as_max_matches(&self) -> usize {
        match self {
            Blastlevel::Megablast => 2,
            Blastlevel::Normal => 25,
            Blastlevel::Minimum => 40,
        }
    }
    /// Number of matches
    pub(crate) fn as_hsps(&self) -> usize {
        match self {
            Blastlevel::Megablast => 5,
            Blastlevel::Normal => 40,
            Blastlevel::Minimum => 60,
        }
    }
}
/// Species error
#[derive(Clone, Debug, PartialEq, Eq)]
pub(crate) enum SpeciesError {
    Invalid(String),
    Blocked,
}
impl Display for SpeciesError {
    /// Formats the value for display.
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        match self {
            Self::Invalid(a) => write!(f, "Invalid: {}", a),
            Self::Blocked => write!(f, "Species is not a jawed vertebrate"),
        }
    }
}
impl std::error::Error for SpeciesError {}
#[derive(Clone, Debug, PartialEq, Eq)]
/// Species indication. ID is NCBI Taxonomy.
pub(crate) struct Species {
    pub(crate) rank: String,
    pub(crate) name: String,
    pub(crate) id: Option<usize>,
}
impl Species {
    /// Returns the getname.
    pub(crate) fn getname(&self) -> &str {
        &self.name
    }
    /// Replaces spaces, slashes and commas with safe characters so the string can be used in filenames.
    pub(crate) fn safestring(&self) -> Cow<'_, str> {
        safestring(self.to_string())
    }
    /// Returns the getid.
    pub(crate) fn getid(&self) -> Option<usize> {
        self.id
    }
    /// Returns whether the species was validated against NCBI.
    pub(crate) fn ischecked(&self) -> bool {
        self.id.is_some()
    }
    /// Returns the getrank.
    pub(crate) fn getrank(&self) -> &str {
        &self.rank
    }
    #[allow(unused)]
    /// Creates a species without checking it against NCBI.
    pub(crate) fn newunchecked<T>(species: T) -> Self
    where
        T: AsRef<str>,
    {
        Self {
            rank: "Species".to_string(),
            name: species.as_ref().to_string(),
            id: None,
        }
    }
    /// Creates a new instance.
    pub(crate) fn new<T>(species: T, email: &Email) -> Result<Self, SpeciesError>
    where
        T: AsRef<str>,
    {
        let (rank, text, id) = match getspeciesfromncbi(&REQUESTCLIENT, email, &species) {
            Ok((rank, b, id)) => (rank, b, Some(id)),
            Err(e) => match e.downcast_ref::<io::Error>() {
                Some(a) if a.kind() == ErrorKind::Unsupported => {
                    return Err(SpeciesError::Blocked);
                }
                Some(b) if b.kind() == InvalidInput => {
                    return Err(SpeciesError::Invalid(b.to_string()));
                }
                Some(_) => {
                    eprintln!("NCBI unavailable, your species won't be checked. Error is {e}");
                    (String::from("Species"), species.as_ref().to_string(), None)
                }
                None => {
                    eprintln!("NCBI issue, your species won't be checked. Error is {e}");
                    (String::from("Species"), species.as_ref().to_string(), None)
                }
            },
        };
        Ok(Self {
            rank,
            name: text,
            id,
        })
    }
}
impl Display for Species {
    /// Formats the value for display.
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        f.write_str(&self.name.to_string())
    }
}
pub(crate) struct ProgressReader<R> {
    pub(crate) reader: R,
    pub(crate) progress_bar: ProgressBar,
    #[allow(dead_code)]
    pub(crate) total_bytes: u64,
}

impl<R: io::Read> io::Read for ProgressReader<R> {
    /// Reads bytes into the buffer and updates the progress bar.
    fn read(&mut self, buf: &mut [u8]) -> io::Result<usize> {
        let bytes_read = self.reader.read(buf)?;
        if bytes_read > 0 {
            self.progress_bar.inc(bytes_read as u64);
        }
        Ok(bytes_read)
    }
}
/// Name of the allele coming from IMGT header or indication
#[derive(Clone, Debug, PartialEq, Eq)]
pub(crate) struct Name {
    pub(crate) numacc: Option<String>,
    pub(crate) gene: String,
    pub(crate) species: String,
    pub(crate) label: Option<String>,
    posstart: Position,
    posend: Position,
    strand: Strand,
}
impl Positionstrand for Name {
    /// Returns the getpositionend.
    fn getpositionend(&self) -> &Position {
        &self.posend
    }
    /// Returns the getpositionstart.
    fn getpositionstart(&self) -> &Position {
        &self.posstart
    }
    /// Returns the getstrand.
    fn getstrand(&self) -> &Strand {
        &self.strand
    }
    /// Sets the end position.
    fn setpositionend(&mut self, end: Position) -> Result<()> {
        if &end < self.getpositionstart() {
            return Err(MyError("Invalid position".to_string()));
        }
        self.posend = end;
        Ok(())
    }
    /// Sets the start position.
    fn setpositionstart(&mut self, start: Position) -> Result<()> {
        if &start > self.getpositionend() {
            return Err(MyError("Invalid position".to_string()));
        }
        self.posstart = start;
        Ok(())
    }
    /// Sets the Strand.
    fn setstrand(&mut self, strand: Strand) {
        self.strand = strand;
    }
}
impl Serialize for Name {
    /// Serializes the value with the given serializer.
    fn serialize<S>(&self, serializer: S) -> Result<S::Ok, S::Error>
    where
        S: serde::Serializer,
    {
        serializer.serialize_str(&self.to_string())
    }
}
impl<'de> Deserialize<'de> for Name {
    /// Deserializes a value of this type from the given deserializer.
    fn deserialize<D>(deserializer: D) -> Result<Self, D::Error>
    where
        D: de::Deserializer<'de>,
    {
        let val: &str = serde::Deserialize::deserialize(deserializer)?;
        Name::from_str(val).map_err(serde::de::Error::custom)
    }
}
impl From<Name> for Genename {
    /// Converts a value of another type into this type.
    fn from(value: Name) -> Self {
        Genename {
            name: value.gene,
            exon: value.label,
        }
    }
}
impl Name {
    /// Returns the allele name part of the BLAST query name.
    pub(crate) fn getallelefromblast(&self) -> &str {
        self.gene.as_str()
    }
    /// Creates a new instance.
    pub(crate) fn new(
        numacc: Option<String>,
        gene: String,
        species: String,
        label: Option<String>,
        posstart: Position,
        posend: Position,
        strand: Strand,
    ) -> Self {
        let (posstart, posend, strand) = if posstart > posend {
            (
                posend,
                posstart,
                if strand.isunknown() {
                    Strand::Minus
                } else {
                    strand
                },
            )
        } else {
            (
                posstart,
                posend,
                if strand.isunknown() {
                    Strand::Plus
                } else {
                    strand
                },
            )
        };
        Self {
            numacc,
            gene,
            species,
            label,
            posstart,
            posend,
            strand,
        }
    }
}
impl Display for Name {
    /// Formats the value for display.
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        f.write_str(&format!(
            "{}|{}|{}|U|{}|{}..{}|",
            self.numacc.clone().unwrap_or("N/A".to_string()),
            self.gene,
            self.species,
            self.label.clone().unwrap_or("REGION".to_string()),
            self.posstart.getobasedpos(),
            self.posend.getobasedpos(),
        ))
    }
}
impl FromStr for Name {
    type Err = String;
    /// Parses a string into this type.
    fn from_str(s: &str) -> Result<Self, Self::Err> {
        let split: Vec<&str> = s.trim_matches('|').split("|").collect();
        let (numacc, gene, species, label, posstart, posend) = if split.len() >= 6 {
            let mut split = split.into_iter();
            let regexp = regex::Regex::new(r"([0-9]+)\..([0-9]+)")
                .unwrap_or_else(|_| unreachable!("Valid regexp"));
            match (
                split.next(),
                split.next(),
                split.next(),
                split.next(),
                split.next(),
                split.next().map(|a| {
                    regexp.captures(a).map(|c| {
                        (
                            c.get(1).map(|a| a.as_str().parse::<u64>()),
                            c.get(2).map(|a| a.as_str().parse::<u64>()),
                        )
                    })
                }),
            ) {
                (Some(a), Some(b), Some(c), .., e, Some(Some((Some(Ok(g)), Some(Ok(h)))))) => {
                    (a, b, c, e, g, h)
                }
                _ => return Err("Invalid formatting".to_string()),
            }
        } else if s.trim().starts_with("NCBI|") {
            let mut split = split.into_iter();
            split.next(); //Skip NCBI| and set isaborne
            let regexp = regex::Regex::new(r"([\w\.]+):([0-9]+)\-([0-9]+)")
                .unwrap_or_else(|_| unreachable!("Valid regexp"));
            match (
                split.next(),
                split.next(),
                split.next().map(|a| {
                    regexp.captures(a).map(|c| {
                        (
                            c.get(1).map(|a| a.as_str()),
                            c.get(2).map(|a| a.as_str().parse::<u64>()),
                            c.get(3).map(|a| a.as_str().parse::<u64>()),
                        )
                    })
                }),
            ) {
                (Some(a), Some(b), Some(Some((Some(numacc), Some(Ok(g)), Some(Ok(h)))))) => {
                    (numacc, a, b, None, g, h)
                }
                _ => {
                    return Err("Invalid formatting".to_string());
                }
            }
        } else {
            return Err("Invalid formatting".to_string());
        };
        let strand =
            if posstart > posend || s.trim().ends_with("rev-comp") || s.trim().ends_with("/rc") {
                Strand::Minus
            } else {
                Strand::Plus
            };
        let (start, end) = (
            Position::newfromoposition(std::cmp::min(posend, posstart)),
            Position::newfromoposition(std::cmp::max(posend, posstart)),
        );
        Ok(Self {
            numacc: if numacc.trim().is_empty() || numacc.trim() == "N/A" {
                None
            } else {
                Some(numacc.trim().to_string())
            },
            gene: gene.to_string(),
            species: species.to_string(),
            label: match label {
                None => None,
                Some(a) if a.trim().is_empty() || a.trim() == "REGION" => None,
                Some(a) => Some(a.to_string()),
            },
            posstart: start,
            posend: end,
            strand,
        })
    }
}
/// Status of loci and alleles
#[derive(Clone, Debug, Default, PartialEq, Eq, Serialize, Hash)]
pub(crate) enum AcceptedStatus {
    #[default]
    Unknown,
    Accepted,
    Rejected,
}
impl Not for AcceptedStatus {
    type Output = Self;

    /// Returns the logical negation of the value.
    fn not(self) -> Self::Output {
        match self {
            AcceptedStatus::Unknown => Self::Unknown,
            AcceptedStatus::Accepted => Self::Rejected,
            AcceptedStatus::Rejected => Self::Accepted,
        }
    }
}
impl Display for AcceptedStatus {
    /// Formats the value for display.
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        match self {
            AcceptedStatus::Unknown => write!(f, "Unknown"),
            AcceptedStatus::Accepted => write!(f, "Accepted"),
            AcceptedStatus::Rejected => write!(f, "Rejected"),
        }
    }
}
impl FromStr for AcceptedStatus {
    type Err = String;

    /// Parses a string into this type.
    fn from_str(s: &str) -> Result<Self, Self::Err> {
        match s.trim().to_ascii_lowercase().as_str() {
            "unknown" => Ok(Self::Unknown),
            "accepted" => Ok(Self::Accepted),
            "rejected" => Ok(Self::Rejected),
            c => Err(format!("expected unknown, accepted and rejected, got {c}")),
        }
    }
}
impl AcceptedStatus {
    /// Returns whether the status is Accepted.
    pub(crate) fn isvalid(&self) -> bool {
        *self == AcceptedStatus::Accepted
    }
    #[allow(dead_code)]
    /// Returns whether the status is Rejected.
    pub(crate) fn isinvalid(&self) -> bool {
        *self == AcceptedStatus::Rejected
    }
    #[allow(dead_code)]
    /// Returns whether the status is Unknown.
    pub(crate) fn isunknown(&self) -> bool {
        *self == AcceptedStatus::Unknown
    }
}
/// Status of valid and motif. Motif can be empty (for validated gene for example)
#[derive(Clone, Debug, Default, PartialEq, Eq, Hash)]
pub(crate) struct OkStatus {
    pub(crate) status: AcceptedStatus,
    pub(crate) motif: Option<String>,
}
impl From<OkStatus> for AcceptedStatus {
    /// Converts a value of another type into this type.
    fn from(value: OkStatus) -> Self {
        value.status
    }
}
impl OkStatus {
    /// Creates a new instance.
    pub(crate) fn new(status: AcceptedStatus, motif: Option<String>) -> Self {
        let (status, motif) = match (status, motif) {
            (a @ AcceptedStatus::Accepted | a @ AcceptedStatus::Unknown, _) => (a, None),
            (a, b) => (a, b),
        };
        Self { status, motif }
    }
    /// Returns the getstatus.
    pub(crate) fn getstatus(&self) -> &AcceptedStatus {
        &self.status
    }
    #[allow(unused)]
    /// Returns the optional motif explanation attached to the status.
    pub(crate) fn getmotif(&self) -> &Option<String> {
        &self.motif
    }
    /// Returns whether the status is validated (Accepted).
    pub(crate) fn isvalidated(&self) -> bool {
        self.status.isvalid()
    }
    #[allow(dead_code)]
    /// Returns whether the status is Rejected.
    pub(crate) fn isrejected(&self) -> bool {
        self.status.isinvalid()
    }
}
impl Display for OkStatus {
    /// Formats the value for display.
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        write!(
            f,
            "{}{}",
            self.status,
            self.motif
                .as_ref()
                .map_or(String::new(), |a| format!(" because {}", a))
        )
    }
}
impl FromStr for OkStatus {
    type Err = String;
    /// Parses a string into this type.
    fn from_str(s: &str) -> Result<Self, Self::Err> {
        let (status, motif) = match s.split_once("because") {
            Some((a, b)) => (AcceptedStatus::from_str(a.trim())?, Some(b.trim())),
            None => (AcceptedStatus::from_str(s.trim())?, None),
        };
        Ok(Self {
            status,
            motif: motif.map(|a| a.to_string()),
        })
    }
}
impl Serialize for OkStatus {
    /// Serializes the value with the given serializer.
    fn serialize<S>(&self, serializer: S) -> Result<S::Ok, S::Error>
    where
        S: serde::Serializer,
    {
        serializer.serialize_str(&format!("{}", self))
    }
}
impl<'de> Deserialize<'de> for OkStatus {
    /// Deserializes a value of this type from the given deserializer.
    fn deserialize<D>(deserializer: D) -> Result<Self, D::Error>
    where
        D: de::Deserializer<'de>,
    {
        let s: &str = Deserialize::deserialize(deserializer)?;
        OkStatus::from_str(s).map_err(de::Error::custom)
    }
}
impl FromStr for Locus {
    type Err = io::Error;
    /// Parses a string into this type.
    fn from_str(value: &str) -> Result<Self, Self::Err> {
        match value.trim().to_ascii_uppercase().as_str() {
            "IGH" => Ok(Locus::IGH),
            "IGK" => Ok(Locus::IGK),
            "IGL" => Ok(Locus::IGL),
            "TRA" | "TRD" => Ok(Locus::TRA),
            "TRB" => Ok(Locus::TRB),
            "TRG" => Ok(Locus::TRG),
            _ => Err(io::Error::new(
                ErrorKind::InvalidInput,
                format!("{} is not a valid locus.", value),
            )),
        }
    }
}
///Parameters of the analysis
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct Params {
    pub(crate) readavg: u64,
    pub(crate) mean: u64,
    pub(crate) phredscore: u64,
}
impl Params {
    /// Creates a new instance.
    pub(crate) fn new(readavg: u64, mean: u64, phredscore: u64) -> Self {
        Self {
            readavg,
            mean,
            phredscore,
        }
    }
    /// Returns the getavg.
    pub(crate) fn getavg(&self) -> u64 {
        self.readavg
    }
    /// Returns the getmean.
    pub(crate) fn getmean(&self) -> u64 {
        self.mean
    }
    /// Returns the getphred.
    pub(crate) fn getphred(&self) -> u64 {
        self.phredscore
    }
    /// Validates the global params (non-zero mean coverage, long enough reads, high enough PHRED).
    pub(crate) fn goodparams(&self) -> io::Result<()> {
        match (self.mean, self.readavg, self.phredscore) {
            (0, ..) => Err(io::Error::new(
                io::ErrorKind::InvalidInput,
                "Probably truncated BAM, you should give extracted length with the argument --extractedlength.",
            )),
            (_, b, _) if b < MIN_READLENGTH => Err(io::Error::new(
                io::ErrorKind::InvalidInput,
                format!(
                    "The average read length of {b} does not exceed {MIN_READLENGTH} bp. For accurate results, please provide long-reads to the software."
                ),
            )),
            (.., c) if c < MIN_PHREDSCORE && c > u64::MIN => Err(io::Error::new(
                io::ErrorKind::InvalidInput,
                format!(
                    "The PHRED score of {c} does not exceed minimum {MIN_PHREDSCORE}. For accurate results, please provide high-quality long-reads to the software."
                ),
            )),
            _ => Ok(()),
        }
    }
}
impl FromStr for Params {
    type Err = String;
    /// Parses a string into this type.
    fn from_str(s: &str) -> Result<Self, Self::Err> {
        //Must be linked to to_string() method
        let trimandparse = |a: &str| {
            let a = a.trim();
            a.parse::<u64>()
        };
        let mut d = s.split(":");
        let (avg, mean, phredscore) = match (
            d.next().map(trimandparse),
            d.next().map(trimandparse),
            d.next().map(trimandparse),
        ) {
            (Some(Ok(a)), Some(Ok(b)), Some(Ok(c))) => (a, b, c),
            _ => return Err("Invalid format retrieved for params".to_string()),
        };
        Ok(Self::new(avg, mean, phredscore))
    }
}
impl Display for Params {
    /// Formats the value for display.
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        write!(f, "{}:{}:{}", self.readavg, self.mean, self.phredscore)
    }
}
/// Status of every position for a gene. Warning and suspicious position lead to [`AcceptedStatus::Rejected`].
#[derive(Clone, Debug, PartialEq, Eq)]
#[allow(clippy::upper_case_acronyms)]
pub enum Alertpos {
    Valid,
    Warning,
    Suspicious,
}
pub(crate) trait Alerting {
    ///Is a warning position
    fn iswarning(&self) -> bool;
    ///Is a suspicious position
    fn issuspicious(&self) -> bool;
    #[allow(dead_code)]
    /// Is a non-suspicious nor warning position
    fn isvalid(&self) -> bool;
}
impl Alertpos {
    /// Creates a new instance.
    fn new(record: &Posread) -> Self {
        let matches = record.getmatch().saturating_sub(record.getinsertion());
        let percent = if record.gettotal() > 0 {
            matches
                .saturating_mul(100)
                .saturating_div(record.gettotal())
        } else {
            0
        };
        match (
            record.percentalerting,
            record.percentwarning,
            record.minreads,
        ) {
            (d, ..) if percent <= d.into() => Self::Suspicious,
            (_, d, e) if matches < e.try_into().unwrap_or(usize::MAX) || percent <= d.into() => {
                Self::Warning
            }
            _ => Self::Valid,
        }
    }
}
impl Alerting for Alertpos {
    ///Is a warning position
    fn iswarning(&self) -> bool {
        matches!(self, Self::Warning)
    }
    ///Is a suspicious position
    fn issuspicious(&self) -> bool {
        matches!(self, Self::Suspicious)
    }
    /// Is a non-suspicious nor warning position
    #[allow(dead_code)]
    fn isvalid(&self) -> bool {
        matches!(self, Self::Valid)
    }
}
/// Position definition based on 0 or 1 depending on the software. Field is private to avoid mistakes.
/// This interpretation is key to avoid mistakes and should be relied every time.
/// Implements addition and substraction, normal and saturating mode
/// For example if the software returns a 0-based position:
/// ```
/// let onepos = Position::newfromoposition(1); //1 for 1-based is very first position
/// assert_eq!(onepos,Position::default()); //which is also default
/// let zeropos = Position::newfromzposition(0); //0 for 0-based is very first position
/// assert_eq!(onepos,zeropos);
/// ```
#[derive(Clone, Copy, Debug, Eq, PartialEq, PartialOrd, Ord, Hash)]
pub(crate) struct Position {
    position: u64,
}
impl Add for Position {
    type Output = Position;
    /// Adds another value to this one.
    fn add(self, rhs: Self) -> Self::Output {
        Position::new(self.position.add(rhs.position))
    }
}
pub(crate) struct PositionRange(pub Position, pub Position);
impl PositionRange {
    #[allow(unused)]
    fn new(one: Position, two: Position) -> Self {
        Self(one, two)
    }
}
impl From<PositionRange> for RangeInclusive<u64> {
    fn from(range: PositionRange) -> Self {
        range.0.getobasedpos()..=range.1.getobasedpos()
    }
}
impl SaturatingAdd for Position {
    fn saturating_add(&self, rhs: &Self) -> Self {
        Position::new(self.position.saturating_add(rhs.position))
    }
}
impl CheckedAdd for Position {
    fn checked_add(&self, v: &Self) -> Option<Self> {
        self.position.checked_add(v.position).map(Position::new)
    }
}
impl Sub for Position {
    type Output = Position;
    /// Subtracts another value from this one.
    fn sub(self, rhs: Self) -> Self::Output {
        Position::new(self.position.sub(rhs.position))
    }
}
impl CheckedSub for Position {
    fn checked_sub(&self, v: &Self) -> Option<Self> {
        self.position.checked_sub(v.position).map(Position::new)
    }
}
impl SaturatingSub for Position {
    fn saturating_sub(&self, rhs: &Self) -> Self {
        Position::new(self.position.saturating_sub(rhs.position))
    }
}
///Serialize as a 1-based position
impl Serialize for Position {
    /// Serializes the value with the given serializer.
    fn serialize<S>(&self, serializer: S) -> Result<S::Ok, S::Error>
    where
        S: serde::Serializer,
    {
        serializer.serialize_u64(self.getobasedpos())
    }
}
impl FromStr for Position {
    type Err = std::num::ParseIntError;

    /// Parses a string (1-based) into this type.
    fn from_str(s: &str) -> Result<Self, Self::Err> {
        Ok(Position::newfromoposition(s.parse()?))
    }
}
impl<'de> Deserialize<'de> for Position {
    /// Deserializes a value (1-based) of this type from the given deserializer.
    fn deserialize<D>(deserializer: D) -> Result<Self, D::Error>
    where
        D: de::Deserializer<'de>,
    {
        let s: &str = de::Deserialize::deserialize(deserializer)?;

        match s.parse::<u64>() {
            Ok(pos) => Ok(Position::newfromoposition(pos)),
            Err(_) => Err(de::Error::invalid_type(
                de::Unexpected::Str(s),
                &"expected u64",
            )),
        }
    }
}
impl Default for Position {
    /// Returns the default value of the type.
    fn default() -> Self {
        Self { position: 0 }
    }
}
impl Position {
    /// Creates a new instance from 0-based position. Prefer using [Self::newfromzposition] or [Self::newfromoposition].
    fn new(position: u64) -> Self {
        Position { position }
    }
    /// Returns the inclusive length between this position and another.
    pub(crate) fn length(&self, other: &Self) -> u64 {
        let min = std::cmp::min(self, other);
        let max = std::cmp::max(self, other);
        max.checked_sub(min)
            .and_then(|f| f.checked_add(&Position::new(1)))
            .unwrap_or(Position::new(0))
            .getzbasedpos() //Calculate the length (+1 already added)
    }
    /// Returns the 0-based position.
    pub(crate) fn getzbasedpos(&self) -> u64 {
        self.position
    }
    /// Returns the 1-based position.
    pub(crate) fn getobasedpos(&self) -> u64 {
        self.position.saturating_add(1)
    }
    /// Creates a position from a 0-based coordinate.
    pub(crate) fn newfromzposition(position: u64) -> Self {
        Self::new(position)
    }
    /// Creates a position from a 1-based coordinate. If position == 0, set to 0.
    pub(crate) fn newfromoposition(position: u64) -> Self {
        Self::new(position.saturating_sub(1))
    }
}
/// Information for every position analyzed for locus, allow to determinate [Alertpos] status.
#[derive(Clone, Debug, PartialEq, Copy)]
pub(crate) struct Posread {
    pub(crate) r#match: usize,
    pub(crate) indel: usize,
    pub(crate) insertion: usize,
    pub(crate) total: usize,
    pub(crate) minreads: u32,
    pub(crate) percentwarning: u8,
    pub(crate) percentalerting: u8,
    pub(crate) softclips: f32,
}
impl Alerting for Posread {
    /// Returns whether iswarning.
    fn iswarning(&self) -> bool {
        self.getstate().iswarning()
    }

    /// Returns whether issuspicious.
    fn issuspicious(&self) -> bool {
        self.getstate().issuspicious()
    }

    /// Returns whether the status is Accepted.
    fn isvalid(&self) -> bool {
        self.getstate().isvalid()
    }
}
impl Default for Posread {
    /// Returns the default value of the type.
    fn default() -> Self {
        Self {
            r#match: 0,
            indel: 0,
            insertion: 0,
            total: 0,
            minreads: MATCHREADS,
            percentwarning: WARNINGPERC,
            percentalerting: ALERTPERC,
            softclips: SOFTCLIPRATIO,
        }
    }
}
impl Posread {
    #[allow(dead_code)]
    /// Creates a new instance.
    pub(crate) fn new(
        r#match: usize,
        indel: usize,
        insert: usize,
        total: usize,
        softclips: f32,
        args: &Args,
    ) -> Result<Self> {
        if r#match + indel > total {
            return Err(MyError(String::from("Invalid total")));
        }
        Ok(Self {
            r#match,
            indel,
            insertion: insert,
            total,
            minreads: args.minreads,
            percentwarning: args.percentwarning,
            percentalerting: args.percentalerting,
            softclips,
        })
    }
    ///Get the state of the position
    fn getstate(&self) -> Alertpos {
        Alertpos::new(self)
    }
    /// Returns the gettotal.
    pub(crate) fn gettotal(&self) -> usize {
        self.total
    }
    /// Returns the number of mismatched reads at this position.
    pub(crate) fn getmismatchcount(&self) -> usize {
        self.getindel().saturating_sub(self.getmatch())
    }
    /// Returns the number of aligned (non-indel) reads at this position.
    pub(crate) fn getindelcount(&self) -> usize {
        self.gettotal().saturating_sub(self.getindel())
    }
    /// Adds to the addtotal counter.
    pub(crate) fn addtotal(&mut self, count: usize) {
        self.total += count
    }
    /// Returns the getmatch.
    pub(crate) fn getmatch(&self) -> usize {
        self.r#match
    }
    /// Adds to the addmatch counter.
    pub(crate) fn addmatch(&mut self, count: usize) {
        self.r#match += count
    }
    /// Returns the getindel.
    pub(crate) fn getindel(&self) -> usize {
        self.indel
    }
    /// Adds to the addindel counter.
    pub(crate) fn addindel(&mut self, count: usize) {
        self.indel += count
    }
    /// Adds to the addinsertion counter.
    pub(crate) fn addinsertion(&mut self, count: usize) {
        self.insertion += count
    }
    /// Returns the getinsertion.
    pub(crate) fn getinsertion(&self) -> usize {
        self.insertion
    }
    /// Adds to the addsoftclip counter.
    pub(crate) fn addsoftclip(&mut self, count: usize) {
        self.softclips += count as f32
    }
    /// Returns the soft-clip ratio at this position.
    pub(crate) fn getsoftclip(&self) -> f32 {
        self.softclips
    }
}
/// Blast result
#[derive(Clone, Debug, Deserialize)]
pub(crate) struct Blast {
    pub(crate) qseqid: Name,
    pub(crate) sseqid: String,
    #[allow(dead_code)]
    pub(crate) qstart: usize,
    #[allow(dead_code)]
    pub(crate) qend: usize,
    pub(crate) sstart: usize,
    pub(crate) send: usize,
    pub(crate) qlen: usize,
    pub(crate) length: usize,
    pub(crate) pident: f32,
    #[allow(dead_code)]
    pub(crate) gaps: usize,
    pub(crate) sseq: String,
    #[serde(skip_deserializing)]
    pub(crate) complement: Strand,
    #[serde(skip_deserializing)]
    pub(crate) status: Status,
}
impl PartialOrd for Blast {
    fn partial_cmp(&self, other: &Self) -> Option<Ordering> {
        Some(self.cmp(other))
    }
}
impl Ord for Blast {
    fn cmp(&self, other: &Self) -> Ordering {
        let a: &dyn Blastcalc = self;
        let b: &dyn Blastcalc = other;
        a.cmp(b)
    }
}
impl PartialEq for Blast {
    fn eq(&self, other: &Self) -> bool {
        let a: &dyn Blastcalc = self;
        let b: &dyn Blastcalc = other;
        a.eq(b)
    }
}
impl Eq for Blast {}
/// Blast results after being treated
#[repr(C)]
#[derive(Clone, Debug, Serialize)]
pub(crate) struct Blastmatch {
    pub(crate) qseqid: Name,
    pub(crate) sseqid: String,
    pub(crate) sseq: String,
    pub(crate) sstart: usize,
    pub(crate) send: usize,
    pub(crate) complement: Strand,
    pub(crate) status: Status,
    pub(crate) identity: f32,
}
impl PartialOrd for Blastmatch {
    fn partial_cmp(&self, other: &Self) -> Option<Ordering> {
        Some(self.cmp(other))
    }
}
impl Ord for Blastmatch {
    fn cmp(&self, other: &Self) -> Ordering {
        let a: &dyn Blastcalc = self;
        let b: &dyn Blastcalc = other;
        a.cmp(b)
    }
}
impl PartialEq for Blastmatch {
    fn eq(&self, other: &Self) -> bool {
        let a: &dyn Blastcalc = self;
        let b: &dyn Blastcalc = other;
        a.eq(b)
    }
}
impl Eq for Blastmatch {}
impl PartialOrd for dyn Blastcalc {
    /// Returns the partial ordering of this value with another, if any.
    fn partial_cmp(&self, other: &Self) -> Option<Ordering> {
        Some(self.cmp(other))
    }
}
impl Ord for dyn Blastcalc {
    /// Compares this value with another for total ordering.
    fn cmp(&self, other: &Self) -> Ordering {
        if self.eq(other) {
            return Equal;
        }
        self.getsubject()
            .cmp(other.getsubject())
            .then(self.getpos().0.cmp(&other.getpos().0))
            .then(self.getpos().1.cmp(&other.getpos().1).reverse())
    }
}
impl PartialEq for dyn Blastcalc {
    /// Tests whether this value equals another.
    fn eq(&self, other: &Self) -> bool {
        self.getsubject() == other.getsubject()
            && self.getpos() == other.getpos()
            && self.getquery() == other.getquery()
    }
}
impl Eq for dyn Blastcalc {}
impl Blastmatch {
    #[allow(clippy::too_many_arguments)]
    /// Creates a new instance.
    pub(crate) fn new(
        qseqid: Name,
        sseqid: String,
        sseq: String,
        sstart: usize,
        send: usize,
        complement: Strand,
        status: Status,
        identity: f32,
    ) -> Self {
        Self {
            qseqid,
            sseqid,
            sseq,
            sstart,
            send,
            complement,
            status,
            identity,
        }
    }
    #[allow(unused)]
    /// Try to parse subject into name
    pub(crate) fn turnsubjectintoname(&self) -> Option<Name> {
        Name::from_str(self.getsubject()).ok()
    }
}
impl Blast {
    /// Sets the match status (Equal / Shorter / New) from identity, query length and alignment length.
    pub(crate) fn setstatus(&mut self) {
        match (self.pident, self.qlen, self.length) {
            (100.0, a, b) if a == b => self.status = Status::Equal,
            (100.0, a, b) if b < a => self.status = Status::Shorter,
            _ => self.status = Status::New,
        }
    }
}
#[allow(clippy::from_over_into)]
//Blastmatch is for matches, should not be converted in the inverted way
impl From<Blast> for Blastmatch {
    /// Converts a value of another type into this type.
    fn from(mut value: Blast) -> Self {
        value.setstatus();
        Blastmatch::new(
            value.qseqid,
            value.sseqid,
            value.sseq,
            value.sstart,
            value.send,
            value.complement,
            value.status,
            value.pident,
        )
    }
}
impl Display for Blastmatch {
    /// Formats the value for display.
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        f.write_str(&format!(
            ">{}{DELIMITERFASTA}{}:{}-{}-{}{DELIMITERFASTA}{}\n{}",
            self.qseqid,
            self.sseqid,
            self.sstart,
            self.send,
            self.complement,
            self.status,
            self.sseq
        ))
    }
}
pub trait Blastcalc {
    #[allow(dead_code)]
    /// Returns the getseq.
    fn getseq(&self) -> Cow<'_, str>;
    /// Returns the getstatus.
    fn getstatus(&self) -> &Status;
    /// Only return new alleles
    fn onlynewalleles(&self) -> bool {
        self.getstatus() == &Status::New
    }
    /// get subject
    fn getsubject(&self) -> &str;
    /// Returns the getpos.
    fn getpos(&self) -> (usize, usize);
    /// Returns the inclusive position range of the hit.
    fn getposrange(&self) -> RangeInclusive<usize> {
        let r = self.getpos();
        r.0..=r.1
    }
    #[allow(dead_code)]
    /// Returns the getstrand.
    fn getstrand(&self) -> &Strand;
    /// Returns the getquery.
    fn getquery(&self) -> &Name;
    /// Is a C region? (works only with GENE-DB release not the motifs)
    fn isacgene(&self) -> bool {
        match (self.getquery().label.as_ref(), self.getallelename()) {
            (Some(label), _)
                if !label.to_lowercase().ends_with("-region")
                    || label.eq_ignore_ascii_case("c-region") =>
            {
                true
            }
            (Some(_), _) => false,
            (None, name) => name.chars().nth(3) == Some('C'),
        }
    }
    /// Returns the allele name of the query.
    fn getallelename(&self) -> &str {
        self.getquery().getallelefromblast()
    }
    /// Get position of the label, not position of the element
    fn getpositionfromsubject(&self) -> Option<(Position, Position, Strand)> {
        getpositionfromblast(self.getsubject())
    }
    /// Get label from subject
    fn getlabelfromsubject(&self) -> Option<String> {
        getlabelfromblast(self.getsubject())
    }
    /// Get chromosome from blast, not position of the element
    #[allow(dead_code)]
    fn getchromosomefromsubject(&self) -> Option<String> {
        getchromosomefromblast(self.getsubject())
    }
    /// Get locus name
    #[allow(dead_code)]
    fn getlocusname(&self) -> Option<Locus> {
        Locus::from_str(self.getallelename().split_at(3).0).ok()
    }
    /// Get identity score
    fn getidentity(&self) -> f32;
}
impl Blastcalc for Blast {
    /// Returns the getseq.
    fn getseq(&self) -> Cow<'_, str> {
        Cow::Borrowed(&self.sseq)
    }
    /// Returns the getsubject.
    fn getsubject(&self) -> &str {
        &self.sseqid
    }
    /// Returns the getstatus.
    fn getstatus(&self) -> &Status {
        &self.status
    }
    /// Returns the getpos.
    fn getpos(&self) -> (usize, usize) {
        (self.sstart, self.send)
    }
    /// Returns the getstrand.
    fn getstrand(&self) -> &Strand {
        &self.complement
    }
    /// Returns the getquery.
    fn getquery(&self) -> &Name {
        &self.qseqid
    }
    /// Returns the percent identity of the hit.
    fn getidentity(&self) -> f32 {
        self.pident
    }
}
impl Blastcalc for Blastmatch {
    /// Get sequence
    fn getseq(&self) -> Cow<'_, str> {
        Cow::Borrowed(&self.sseq)
    }
    /// Returns the getsubject.
    fn getsubject(&self) -> &str {
        &self.sseqid
    }
    /// Returns the getstatus.
    fn getstatus(&self) -> &Status {
        &self.status
    }
    /// Returns the getstrand.
    fn getstrand(&self) -> &Strand {
        &self.complement
    }
    /// Returns the getpos.
    fn getpos(&self) -> (usize, usize) {
        (self.sstart, self.send)
    }
    /// Query id
    fn getquery(&self) -> &Name {
        &self.qseqid
    }
    /// Get identity
    fn getidentity(&self) -> f32 {
        self.identity
    }
}
/// Struct to print FASTA sequences
#[derive(Clone, Debug)]
pub(crate) struct Newfasta {
    qseqid: Name,
    sseqid: String,
    sseq: String,
    pos: RangeInclusive<usize>,
    status: Status,
    strand: Strand,
    identity: f32,
}
impl Blastcalc for Newfasta {
    /// Get sequence
    fn getseq(&self) -> Cow<'_, str> {
        Cow::Borrowed(&self.sseq)
    }
    /// Returns the getsubject.
    fn getsubject(&self) -> &str {
        &self.sseqid
    }
    /// Returns the getstatus.
    fn getstatus(&self) -> &Status {
        &self.status
    }
    /// Returns the getpos.
    fn getpos(&self) -> (usize, usize) {
        (*self.pos.start(), *self.pos.end())
    }
    /// Returns the getstrand.
    fn getstrand(&self) -> &Strand {
        &self.strand
    }
    /// Query id
    fn getquery(&self) -> &Name {
        &self.qseqid
    }
    /// Get identity
    fn getidentity(&self) -> f32 {
        self.identity
    }
}
impl Seqresult for Newfasta {}
impl From<&dyn Blastcalc> for Newfasta {
    /// Converts a value of another type into this type.
    fn from(value: &dyn Blastcalc) -> Self {
        Self {
            qseqid: value.getquery().clone(),
            sseqid: value.getsubject().to_string(),
            sseq: value.getseq().to_string(),
            pos: value.getposrange(),
            strand: value.getstrand().clone(),
            status: value.getstatus().clone(),
            identity: value.getidentity(),
        }
    }
}
pub(crate) trait Seqresult: Blastcalc {}
impl FromStr for Status {
    type Err = io::Error;
    fn from_str(value: &str) -> std::prelude::v1::Result<Self, Self::Err> {
        match value.to_lowercase().as_str() {
            "shorter" | "short" => Ok(Status::Shorter),
            "equal" | "eq" => Ok(Status::Equal),
            "new" => Ok(Self::New),
            _ => Err(io::Error::new(
                ErrorKind::InvalidData,
                "{value} is not valid, expect shorter, new or equal",
            )),
        }
    }
}
/// Status of a sequence compared to release
#[derive(Clone, Debug, Default, PartialEq, Eq)]
pub(crate) enum Status {
    #[default]
    Shorter,
    Equal,
    New,
}
impl Serialize for Status {
    /// Serializes the value with the given serializer.
    fn serialize<S>(&self, serializer: S) -> Result<S::Ok, S::Error>
    where
        S: serde::Serializer,
    {
        serializer.serialize_str(&self.to_serialize())
    }
}
impl Status {
    /// Returns the gene name in serialized form.
    pub(crate) fn to_serialize(&self) -> Cow<'_, str> {
        Cow::Owned(match self {
            Status::Shorter => "shorter".to_string(),
            Status::Equal => "equal".to_string(),
            Status::New => "new".to_string(),
        })
    }
}
impl Display for Status {
    /// Formats the value for display.
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        f.write_str(&format!("{}", self.to_serialize()))
    }
}
/* impl Newfasta {
    pub(crate) fn multipledeserialize(data: String) -> io::Result<Vec<Self>> {
        let mut elements = Vec::new();
        for elem in data.trim().trim_matches('>').split(">") {
            let elem =
                Newfasta::from_str(elem).map_err(|e| io::Error::new(ErrorKind::InvalidData, e))?;
            elements.push(elem);
        }
        Ok(elements)
    }
} */
impl std::fmt::Display for &dyn Seqresult {
    /// Formats the value for display.
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        let (start, end) = self.getpos();
        write!(
            f,
            ">{}{DELIMITERFASTA}{}{DELIMITERFASTA}{}-{}{}{DELIMITERFASTA}{}{DELIMITERFASTA}{}\n{}",
            self.getquery(),
            self.getsubject(),
            start,
            end,
            if self.getstrand().isrev() { "/rc" } else { "" },
            self.getstatus().to_serialize(),
            self.getidentity(),
            self.getseq(),
        )
    }
}
impl FromStr for Newfasta {
    type Err = String;

    /// Parses a string into this type.
    fn from_str(s: &str) -> Result<Self, Self::Err> {
        let s = if let Some(a) = s.trim().strip_prefix('>') {
            a
        } else {
            return Err("Does not start with fasta format".to_string());
        };
        let (data, seq) = match s.split_once('\n') {
            Some((a, b)) => (a, b),
            None => return Err("No sequence found".to_string()),
        };
        let seq = regex::Regex::new(r"\s+")
            .unwrap_or_else(|_| unreachable!("Regex is ok"))
            .replace_all(seq, "")
            .to_ascii_lowercase();
        if seq
            .chars()
            .any(|p| !p.is_ascii_alphabetic() || !['n', 'c', 'a', 't'].contains(&p))
        {
            return Err("Sequence has invalid nucleotides. Only atcgn are accepted.".to_string());
        }
        let txt = format!("{}", DELIMITERFASTA);
        let data = data.replace("-", txt.as_str());
        let split: Vec<&str> = data.splitn(6, DELIMITERFASTA).collect();
        if split.len() < 6 {
            return Err("Invalid header".to_string());
        }
        let [query, subject, start, end, status, identity] = split[..6] else {
            return Err("Invalid header".to_string());
        };
        let query = if let Ok(a) = Name::from_str(query) {
            a
        } else {
            return Err("Invalid header".to_string());
        };
        let status = match Status::from_str(status) {
            Ok(b) => b,
            Err(_) => return Err("Status is invalid".to_string()),
        };
        let (start, end, complement) = match (
            start.parse::<usize>(),
            end.strip_suffix("/rc"),
            end.trim_end_matches("/rc").parse::<usize>(),
        ) {
            (Ok(a), c, Ok(b)) if b >= a => (a, b, c.map_or(Strand::Plus, |_| Strand::Minus)),
            _ => return Err("Position are invalid".to_string()),
        };
        Ok(Newfasta {
            qseqid: query,
            sseqid: subject.to_string(),
            sseq: seq,
            pos: (start..=end),
            strand: complement,
            status,
            identity: identity.parse::<f32>().unwrap_or(0f32),
        })
    }
}
#[derive(Debug)]
pub(crate) struct MyError(String);
pub type Result<T, E = MyError> = std::result::Result<T, E>;
impl std::fmt::Display for MyError {
    /// Formats the value for display.
    fn fmt(&self, f: &mut std::fmt::Formatter) -> std::fmt::Result {
        write!(f, "{}", self.0)
    }
}
impl std::error::Error for MyError {}
impl Display for Locus {
    /// Formats the value for display.
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        match self {
            Locus::IGH => write!(f, "IGH"),
            Locus::IGK => write!(f, "IGK"),
            Locus::IGL => write!(f, "IGL"),
            Locus::TRA => write!(f, "TRA/TRD"),
            Locus::TRB => write!(f, "TRB"),
            Locus::TRG => write!(f, "TRG"),
        }
    }
}
/// Haplotype
#[derive(Clone, Debug, PartialEq, Eq, Default, PartialOrd, Ord, Hash, EnumIter)]
pub(crate) enum Haplotype {
    #[default]
    Primary,
    Alternate,
}
impl Not for Haplotype {
    type Output = Self;
    /// Returns the logical negation of the value.
    fn not(self) -> Self::Output {
        match self {
            Haplotype::Primary => Haplotype::Alternate,
            Haplotype::Alternate => Haplotype::Primary,
        }
    }
}
impl FromStr for Haplotype {
    type Err = String;

    /// Parses a string into this type.
    fn from_str(s: &str) -> Result<Self, Self::Err> {
        match s.to_lowercase().as_str() {
            "primary" | "pri" | "p" => Ok(Haplotype::Primary),
            "alternate" | "alt" | "a" => Ok(Haplotype::Alternate),
            _ => Err("Invalid haplotype".to_string()),
        }
    }
}
impl<'de> Deserialize<'de> for Haplotype {
    /// Deserializes a value of this type from the given deserializer.
    fn deserialize<D>(deserializer: D) -> Result<Self, D::Error>
    where
        D: de::Deserializer<'de>,
    {
        let s: &str = de::Deserialize::deserialize(deserializer)?;
        Haplotype::from_str(s).map_err(|_| {
            de::Error::unknown_variant(s, &["primary or pri or p", "alternate or alt or a"])
        })
    }
}
impl Serialize for Haplotype {
    /// Serializes the value with the given serializer.
    fn serialize<S>(&self, serializer: S) -> Result<S::Ok, S::Error>
    where
        S: serde::Serializer,
    {
        match self {
            Haplotype::Primary => serializer.serialize_str("Primary"),
            Haplotype::Alternate => serializer.serialize_str("Alternate"),
        }
    }
}
impl Display for Haplotype {
    /// Formats the value for display.
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        match self {
            Self::Primary => write!(f, "Primary"),
            Self::Alternate => write!(f, "Alternate"),
        }
    }
}
impl Haplotype {
    /// Returns whether this is the primary haplotype.
    pub(crate) fn isprimary(&self) -> bool {
        self == &Haplotype::Primary
    }
    #[allow(dead_code)]
    /// Returns whether this is the alternate haplotype.
    pub(crate) fn isalternate(&self) -> bool {
        self == &Haplotype::Alternate
    }
}
/// Name and exon of a gene
#[derive(Clone, Debug, PartialEq, Eq, Hash)]
pub(crate) struct Genename {
    pub(crate) name: String,
    pub(crate) exon: Option<String>,
}
impl Genename {
    #[allow(dead_code)]
    /// Returns the locus parsed from the query name, if any.
    pub(crate) fn getlocusname(&self) -> Option<Locus> {
        Locus::from_str(self.name.split_at(3).0).ok()
    }
    ///Same as deserialize when it comes to exon, should be merged
    pub(crate) fn new<T>(name: T, exon: Option<String>) -> io::Result<Self>
    where
        T: Into<String>,
    {
        let name = name.into();
        if name
            .chars()
            .any(|f| !f.is_ascii() || f.is_ascii_whitespace())
        {
            return Err(io::Error::new(InvalidInput, "Invalid name for gene {name}"));
        }
        if let Some(a) = exon.as_ref()
            && a.chars().any(|f| !f.is_ascii() || f.is_ascii_whitespace())
        {
            return Err(io::Error::new(
                InvalidInput,
                "Invalid name for gene {name} exon {a}",
            ));
        }
        Ok(Self { name, exon })
    }
}
impl<'de> Deserialize<'de> for Genename {
    /// Deserializes a value of this type from the given deserializer.
    fn deserialize<D>(deserializer: D) -> Result<Self, D::Error>
    where
        D: de::Deserializer<'de>,
    {
        let s: &str = Deserialize::deserialize(deserializer)?;
        if s.chars().any(|f| !f.is_ascii() || f.is_ascii_whitespace()) {
            return Err(serde::de::Error::custom("Invalid formatting"));
        }
        let (name, exon) = match s.trim().split_once('_') {
            Some((a, b)) => (a.to_string(), Some(b.to_string())),
            None => (s.trim().to_string(), None),
        };
        Ok(Self { name, exon })
    }
}
impl Serialize for Genename {
    /// Serializes the value with the given serializer.
    fn serialize<S>(&self, serializer: S) -> Result<S::Ok, S::Error>
    where
        S: serde::Serializer,
    {
        serializer.serialize_str(&self.to_string())
    }
}
impl Display for Genename {
    /// Formats the value for display.
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        write!(
            f,
            "{}{}",
            self.name,
            self.exon
                .as_ref()
                .map(|a| format!("_{}", a))
                .unwrap_or_default()
        )
    }
}
/// Informations for each gene
#[derive(Clone, Debug, Deserialize, Serialize)]
pub(crate) struct GeneInfos {
    pub(crate) gene: Genename,
    pub(crate) chromosome: String,
    strand: Strand,
    start: Position,
    end: Position,
    #[serde(skip_deserializing)]
    pub(crate) status: OkStatus,
}
impl Positionstrand for GeneInfos {
    /// Returns the getpositionend.
    fn getpositionend(&self) -> &Position {
        &self.end
    }
    /// Returns the getpositionstart.
    fn getpositionstart(&self) -> &Position {
        &self.start
    }
    /// Returns the getstrand.
    fn getstrand(&self) -> &Strand {
        &self.strand
    }
    /// Sets the end position.
    fn setpositionend(&mut self, end: Position) -> Result<()> {
        if &end < self.getpositionstart() {
            return Err(MyError("Invalid position".to_string()));
        }
        self.end = end;
        Ok(())
    }
    /// Sets the start position.
    fn setpositionstart(&mut self, start: Position) -> Result<()> {
        if &start > self.getpositionend() {
            return Err(MyError("Invalid position".to_string()));
        }
        self.start = start;
        Ok(())
    }
    /// Sets the strand.
    fn setstrand(&mut self, strand: Strand) {
        self.strand = strand;
    }
}
impl GeneInfos {
    /// Creates a new instance.
    pub(crate) fn new(
        gene: Genename,
        chromosome: String,
        strand: Strand,
        start: Position,
        end: Position,
    ) -> Self {
        GeneInfos {
            gene,
            chromosome,
            strand,
            start,
            end,
            status: OkStatus::default(),
        }
    }
    /// Builds a structured `Name` for this gene in the given species.
    pub(crate) fn settoname(&self, spec: &Species) -> Name {
        Name::new(
            Some(self.getchromosome().to_string()),
            self.getgene().to_string(),
            spec.safestring().to_string(),
            self.getgene().exon.clone(),
            *self.getstart(),
            *self.getend(),
            self.getstrand().clone(),
        )
    }
    /// Writes the gene sequence extracted from the assembly to the FASTA writer.
    pub(crate) fn addtosequence<T>(
        &self,
        seq: T,
        fasta: &mut fasta::Writer<File>,
        spec: &Species,
    ) -> io::Result<()>
    where
        T: AsRef<[u8]>,
    {
        let gene = self.settoname(spec);
        fasta.write(&gene.to_string(), None, seq.as_ref())
    }
    /// Extracts the gene sequence from the assembly reader.
    pub(crate) fn extractsequence(
        &self,
        fasta: &mut fasta::IndexedReader<File>,
    ) -> io::Result<String> {
        let (startpos, endpos) = (
            self.getstart().getzbasedpos(),
            self.getend().getobasedpos(), //Because stop is exclusive
        );
        fasta.fetch(self.getchromosome(), startpos, endpos)?;
        let length = self.getlength();
        let mut cap = Vec::with_capacity(length.try_into().unwrap_or(0));
        fasta.read(&mut cap)?;
        let alphabet = bio::alphabets::dna::iupac_alphabet();
        if !cap.is_ascii() && !alphabet.is_word(&cap) {
            return Err(io::Error::new(
                io::ErrorKind::InvalidData,
                format!(
                    "Sequence from {}:{}-{} is invalid (contains invalid nucleotide). Must contain {}.",
                    self.getchromosome(),
                    startpos,
                    endpos,
                    alphabet.symbols.iter().fold(String::new(), |mut acc, a| {
                        if let Ok(a) = a.try_into()
                            && let Some(b) = char::from_u32(a)
                        {
                            acc.push(b);
                            acc
                        } else {
                            acc
                        }
                    })
                ),
            ));
        }
        if self.strand.isrev() {
            cap = bio::alphabets::dna::revcomp(&cap);
        }
        String::from_utf8(cap)
            .map(|a| a.to_ascii_lowercase())
            .map_err(|e| io::Error::new(io::ErrorKind::InvalidData, e))
    }
    /// Returns the length of the region.
    pub(crate) fn getlength(&self) -> u64 {
        self.end.length(&self.start)
    }
}
impl GenesList for GeneInfos {
    /// Returns the getgene.
    fn getgene(&self) -> &Genename {
        &self.gene
    }
    /// Returns the getchromosome.
    fn getchromosome(&self) -> &str {
        &self.chromosome
    }
    /// Sets the gene name.
    fn setgene(&mut self, gene: Genename) {
        self.gene = gene;
    }
    /// Sets the chromosome.
    fn setchromosome(&mut self, chromosome: String) {
        self.chromosome = chromosome;
    }

    /// Returns the getstatus.
    fn getstatus(&self) -> &OkStatus {
        &self.status
    }

    /// Updates the validation status of the gene.
    fn alterstatus(&mut self, status: OkStatus) {
        self.status = status;
    }
    /// Returns the getstart.
    fn getstart(&self) -> &Position {
        &self.start
    }
    /// Returns the getend.
    fn getend(&self) -> &Position {
        &self.end
    }
}
impl LocusInfos {
    /// Performs the `newfromlocushap` operation.
    pub(crate) fn newfromlocushap(
        locushap: LocusHaplo,
        contig: String,
        start: Position,
        end: Position,
        strand: Strand,
    ) -> Self {
        Self {
            locusinfo: locushap,
            contig,
            start,
            end,
            strand,
            status: OkStatus::default(),
        }
    }
    /// Creates a new instance.
    pub(crate) fn new(
        locus: Locus,
        haplotype: Haplotype,
        contig: String,
        start: Position,
        end: Position,
        strand: Strand,
    ) -> Self {
        Self {
            locusinfo: LocusHaplo::new(locus, haplotype),
            contig,
            start,
            end,
            strand,
            status: OkStatus::default(),
        }
    }
    /// Returns the getcontig.
    pub(crate) fn getcontig(&self) -> &String {
        &self.contig
    }
    /// Returns the locus of the pair.
    pub(crate) fn getlocus(&self) -> &Locus {
        &self.locusinfo.locus
    }
    /// Fetches the locus region from the BAM reader.
    pub(crate) fn fetch(
        &self,
        reader: &mut IndexedReader,
    ) -> Result<(), extended_htslib::errors::Error> {
        reader.fetch((
            &self.getcontig(),
            self.start.getzbasedpos(),
            self.end.getobasedpos(),
        ))
    }
    /// Returns the gethaplotype.
    pub(crate) fn gethaplotype(&self) -> &Haplotype {
        &self.locusinfo.haplo
    }
    #[allow(unused)]
    /// Returns the getlocushaplo.
    pub(crate) fn getlocushaplo(&self) -> &LocusHaplo {
        &self.locusinfo
    }
    /// Returns the full locus length, taking telomeric positions into account.
    pub(crate) fn getfulllength(&self, args: &Args) -> Option<Position> {
        let read = getassemblyreader(args).ok()?;
        read.index
            .sequences()
            .into_iter()
            .find(|p| &p.name == self.getcontig())
            .map(|b| Position::newfromoposition(b.len))
    }
    /// Returns the getstatus.
    pub(crate) fn getstatus(&self) -> &OkStatus {
        &self.status
    }
    /// Sets the match status (Equal / Shorter / New) from identity, query length and alignment length.
    pub(crate) fn setstatus(
        &mut self,
        mean: u64,
        args: &Args,
        pos: &BTreeMap<Position, HashMapinfo>,
    ) {
        self.status = locusisokay(
            mean,
            &self
                .getfulllength(args)
                .unwrap_or_else(|| Position::new(u64::MAX)),
            &pos.values().collect_vec(),
        )
    }
    /// Get position for alignment
    ///
    /// fullposition: maps a BLAST hit (query coords sstart/send) onto full locus
    /// coordinates. On the reverse locus strand, positions are mirrored around
    /// `qseqid.posend`; on the forward strand they are offset from `qseqid.posstart`
    /// (note: `end` is computed by *subtracting* `send`, because BLAST reports
    /// sstart <= send on the subject while the query end corresponds to the
    /// smaller subject coordinate on a reverse-strand query).
    #[allow(dead_code)]
    pub(crate) fn fullposition(&self, record: &Blastmatch) -> Option<(Position, Position, Strand)> {
        let (start, end) = if self.strand.isrev() {
            let end =
                record.qseqid.posend - Position::newfromzposition(record.sstart.try_into().ok()?);
            let start =
                record.qseqid.posend - Position::newfromzposition(record.send.try_into().ok()?);
            (start, end)
        } else {
            let start =
                record.qseqid.posstart + Position::newfromzposition(record.sstart.try_into().ok()?);
            let end =
                record.qseqid.posstart - Position::newfromzposition(record.send.try_into().ok()?);
            (start, end)
        };
        let complement = record.qseqid.strand.isrev() ^ record.getstrand().isrev();
        Some((
            start,
            end,
            if complement {
                Strand::Minus
            } else {
                Strand::Plus
            },
        ))
    }
    /// Converts assembly coordinates of a hit into locus-relative coordinates.
    ///
    /// locusinposition / positioninlocus: inverse mappings between locus-relative
    /// and assembly coordinates; both flip start/end when the locus is on the
    /// minus strand and XOR the strands (`matchcomplement ^ complement`) to get
    /// the effective strand.
    pub(crate) fn locusinposition(
        &self,
        newstart: &Position,
        newend: &Position,
        complement: &Strand,
        matchstart: &Position,
        matchend: &Position,
        matchcomplement: &Strand,
    ) -> Option<(Position, Position, Strand)> {
        if newend.length(newstart) < matchend.length(matchstart) {
            return None;
        }
        let (start, end) = if self.strand.isrev() {
            let end = newend.getobasedpos() - std::cmp::min(matchstart, matchend).getobasedpos();
            let start = newend.getobasedpos() - std::cmp::max(matchstart, matchend).getobasedpos();
            (start, end)
        } else {
            let start =
                newstart.getobasedpos() + std::cmp::min(matchstart, matchend).getobasedpos();
            let end = newstart.getobasedpos() + std::cmp::max(matchstart, matchend).getobasedpos();
            (start, end)
        };
        let complement = matchcomplement.isrev() ^ complement.isrev();
        Some((
            Position::newfromoposition(start),
            Position::newfromoposition(end),
            if complement {
                Strand::Minus
            } else {
                Strand::Plus
            },
        ))
    }
    /// locusinposition / positioninlocus: inverse mappings between locus-relative
    /// and assembly coordinates; both flip start/end when the locus is on the
    /// minus strand and XOR the strands (`matchcomplement ^ complement`) to get
    /// the effective strand.
    pub(crate) fn positioninlocus(
        &self,
        start: &Position,
        end: &Position,
        complement: &Strand,
    ) -> Option<(Position, Position, Strand)> {
        if start > end || end.length(start) > self.getlength() {
            return None;
        }
        if self.strand.isrev() {
            let newend = self
                .end
                .getobasedpos()
                .saturating_sub(std::cmp::min(end.getobasedpos(), start.getobasedpos()));
            let newstart = self
                .end
                .getobasedpos()
                .saturating_sub(std::cmp::max(end.getobasedpos(), start.getobasedpos()));
            let complement = !complement.clone();
            Some((
                Position::newfromoposition(newstart),
                Position::newfromoposition(newend),
                complement,
            ))
        } else {
            let newstart = self
                .start
                .getobasedpos()
                .saturating_add(start.getobasedpos());
            let newend = self.start.getobasedpos().saturating_add(end.getobasedpos());
            let complement = complement.clone();
            Some((
                Position::newfromoposition(newstart),
                Position::newfromoposition(newend),
                complement,
            ))
        }
    }
    /// Extracts the gene sequence from the assembly reader.
    pub(crate) fn extractsequence(
        &self,
        fasta: &mut fasta::IndexedReader<File>,
    ) -> io::Result<String> {
        let fake = GeneInfos {
            gene: Genename::new("FAKE", None)?,
            chromosome: self.getcontig().clone(),
            start: self.start,
            end: self.end,
            strand: self.strand.clone(),
            status: OkStatus::default(),
        };
        fake.extractsequence(fasta)
    }
    /// Returns the length of the region.
    pub(crate) fn getlength(&self) -> u64 {
        self.end.length(&self.start)
    }
}
impl PartialEq for GeneInfos {
    /// Tests whether this value equals another.
    fn eq(&self, other: &Self) -> bool {
        self.gene == other.gene
    }
}
impl std::hash::Hash for GeneInfos {
    /// Hashes the value into the given hasher.
    fn hash<H: std::hash::Hasher>(&self, state: &mut H) {
        self.gene.hash(state);
    }
}
impl PartialOrd for GeneInfos {
    /// Returns the partial ordering of this value with another, if any.
    fn partial_cmp(&self, other: &Self) -> Option<std::cmp::Ordering> {
        Some(self.cmp(other))
    }
}
impl Ord for GeneInfos {
    //Filter by chromosome, then by start ASC and end DESC
    /// Compares this value with another for total ordering.
    fn cmp(&self, other: &Self) -> std::cmp::Ordering {
        /* match self
            .getgene()
            .getlocusname()
            .cmp(&other.getgene().getlocusname())
        {
            std::cmp::Ordering::Equal => match self.chromosome.cmp(&other.chromosome) {
                std::cmp::Ordering::Equal => match self.start.cmp(&other.start) {
                    std::cmp::Ordering::Equal => self.end.cmp(&other.end).reverse(),
                    ord => ord,
                },
                e => e,
            },
            ord => ord,
        } */
        if self.eq(other) {
            return Equal;
        }
        match self.chromosome.cmp(&other.chromosome) {
            std::cmp::Ordering::Equal => match self.start.cmp(&other.start) {
                std::cmp::Ordering::Equal => self.end.cmp(&other.end).reverse(),
                ord => ord,
            },
            e => e,
        }
    }
}
impl Eq for GeneInfos {}
/// Strand
#[derive(Clone, Debug, Default, Serialize, PartialEq, Eq, Hash)]
pub(crate) enum Strand {
    #[default]
    Unknown,
    Plus,
    Minus,
}
impl Strand {
    /// Returns whether the status is Unknown.
    pub(crate) fn isunknown(&self) -> bool {
        self == &Strand::Unknown
    }
    /// Returns whether the strand is the reverse (minus) strand.
    pub(crate) fn isrev(&self) -> bool {
        self == &Strand::Minus
    }
    #[allow(unused)]
    /// Returns whether the strand is the forward (plus) strand.
    pub(crate) fn isfwd(&self) -> bool {
        self == &Strand::Plus
    }
}
impl Not for Strand {
    type Output = Self;

    /// Returns the logical negation of the value.
    fn not(self) -> Self::Output {
        match self {
            Strand::Plus => Strand::Minus,
            Strand::Minus => Strand::Plus,
            Strand::Unknown => Strand::Unknown,
        }
    }
}
impl<'de> Deserialize<'de> for Strand {
    /// Deserializes a value of this type from the given deserializer.
    fn deserialize<D>(deserializer: D) -> Result<Self, D::Error>
    where
        D: de::Deserializer<'de>,
    {
        let s: &str = de::Deserialize::deserialize(deserializer)?;

        match s.to_lowercase().as_str() {
            "1" | "-" | "minus" | "reverse" | "rev" => Ok(Strand::Minus),
            "0" | "+" | "plus" | "forward" | "fwd" => Ok(Strand::Plus),
            _ => Err(de::Error::unknown_variant(
                s,
                &[
                    "1 or - or minus or reverse or rev",
                    "0 or + or plus or forward or fwd",
                ],
            )),
        }
    }
}
impl Display for Strand {
    /// Formats the value for display.
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        match self {
            Self::Plus => write!(f, "FWD"),
            Self::Minus => write!(f, "REV"),
            Self::Unknown => write!(f, "Unknown"),
        }
    }
}
pub trait GenesList {
    /// Returns the getgene.
    fn getgene(&self) -> &Genename;
    /// Returns the chromosome.
    fn getchromosome(&self) -> &str;
    /// Sets the setgene.
    fn setgene(&mut self, gene: Genename);
    #[allow(unused)]
    /// Sets the chromosome.
    fn setchromosome(&mut self, chromosome: String);
    #[allow(dead_code)]
    /// Returns the getstatus.
    fn getstatus(&self) -> &OkStatus;
    /// Updates the validation status of the gene.
    fn alterstatus(&mut self, status: OkStatus);
    /// Sets the match status (Equal / Shorter / New) from identity, query length and alignment length.
    fn setstatus(&mut self, reads100m: usize, hash: &BTreeMap<Position, Posread>) {
        self.alterstatus(geneisokay(reads100m, hash));
    }
    /// Returns the getstart.
    fn getstart(&self) -> &Position;
    /// Returns the getend.
    fn getend(&self) -> &Position;
}
#[derive(Clone, Debug, PartialEq, Eq)]
/// PHRED scores indexed by gene position, with one vector per position.
pub(crate) struct Phred(Vec<Vec<u8>>);
impl Phred {
    /// Creates a new instance.
    pub(crate) fn new(score: Vec<Vec<u8>>) -> Self {
        Phred(score)
    }
    /// Get the median quality at a position.
    pub(crate) fn avgpos(&self, pos: usize) -> Option<u8> {
        let score = self.0.get(pos)?.clone();
        if score.is_empty() {
            return None;
        }
        let length = score.len();
        let val = score
            .into_iter()
            .map(|b| if b == u8::MAX { 0 } else { b })
            .sorted_unstable()
            .nth(length / 2)
            .unwrap_or(0);
        Some(val)
    }
    /// Returns the quality scores for each gene position.
    #[allow(unused)]
    pub(crate) fn getscore(&self) -> Vec<&[u8]> {
        self.0.iter().map(Vec::as_slice).collect()
    }
}
impl IntoIterator for Phred {
    type IntoIter = std::vec::IntoIter<Vec<u8>>;
    type Item = Vec<u8>;
    /// Converts the value into an iterator.
    fn into_iter(self) -> Self::IntoIter {
        self.0.into_iter()
    }
}
/// Hit of a gene on release, needs geneinfosfinish because of filtering
#[derive(Clone, Debug)]
pub(crate) struct Genehit {
    pub(crate) geneinfo: GeneInfosFinish,
    pub(crate) hit: Option<Blastmatch>,
}
impl Eq for Genehit {}
impl PartialEq for Genehit {
    /// Tests whether this value equals another.
    fn eq(&self, other: &Self) -> bool {
        self.geneinfo.eq(&other.geneinfo)
    }
}
impl Ord for Genehit {
    /// Compares this value with another for total ordering.
    fn cmp(&self, other: &Self) -> Ordering {
        if self.eq(other) {
            return Equal;
        }
        self.geneinfo.cmp(&other.geneinfo)
    }
}
impl PartialOrd for Genehit {
    /// Returns the partial ordering of this value with another, if any.
    fn partial_cmp(&self, other: &Self) -> Option<Ordering> {
        Some(self.cmp(other))
    }
}
impl Genehit {
    ///Construct a Vec of Genehit from Geneinfosfinish and Blastmatch
    pub(crate) fn constructfromvec(
        list: &[GeneInfosFinish],
        realspecies: &Species,
        hit: &[Blastmatch],
    ) -> Vec<Self> {
        let mut construct = Vec::new();
        construct.reserve_exact(list.len());
        for gene in list {
            let find = hit.iter().find(|p| {
                let genesubject = GeneInfos::from(gene.clone()).settoname(realspecies);
                //todo!("When it is full hit, depends on position and score");
                p.getsubject() == genesubject.to_string()
                    || (gene.getchromosome() == p.getsubject()
                        && u64::try_from(p.sstart)
                            .is_ok_and(|val| val == gene.getstart().getobasedpos())
                        && u64::try_from(p.send)
                            .is_ok_and(|val| val == gene.getend().getobasedpos()))
            }); //Full gene match or assembly match
            let new = Self::new(gene.clone(), find.cloned());
            construct.push(new);
        }
        construct
    }
    /// Returns the getgeneinfo.
    #[allow(unused)]
    pub(crate) fn getgeneinfo(&self) -> &GeneInfosFinish {
        &self.geneinfo
    }
    /// Returns the gethit.
    pub(crate) fn gethit(&self) -> Option<&Blastmatch> {
        self.hit.as_ref()
    }
    /// Creates a new instance.
    pub(crate) fn new(geneinfo: GeneInfosFinish, hit: Option<Blastmatch>) -> Self {
        Genehit { geneinfo, hit }
    }
    /// Returns whether the hit is a new allele, if a hit exists.
    pub(crate) fn isnewallele(&self) -> Option<bool> {
        self.hit.as_ref().map(|a| a.onlynewalleles())
    }
    /// Returns the getstatus.
    pub(crate) fn getstatus(&self) -> &OkStatus {
        self.geneinfo.getstatus()
    }
    /// Returns whether the hit is both a new allele and validated.
    pub(crate) fn isnewalleleandvalid(&self) -> bool {
        self.isnewallele()
            .is_some_and(|f| f && self.getstatus().getstatus().isvalid())
    }
}
impl GenesList for Genehit {
    fn alterstatus(&mut self, status: OkStatus) {
        self.geneinfo.alterstatus(status);
    }
    fn getchromosome(&self) -> &str {
        self.geneinfo.getchromosome()
    }
    fn getend(&self) -> &Position {
        self.geneinfo.getend()
    }
    fn getgene(&self) -> &Genename {
        self.geneinfo.getgene()
    }
    fn getstart(&self) -> &Position {
        &self.geneinfo.start
    }
    fn getstatus(&self) -> &OkStatus {
        self.geneinfo.getstatus()
    }
    fn setchromosome(&mut self, chromosome: String) {
        self.geneinfo.setchromosome(chromosome);
    }
    fn setgene(&mut self, gene: Genename) {
        self.geneinfo.setgene(gene);
    }
}
impl From<GeneInfosFinish> for Genehit {
    /// Converts a value of another type into this type.
    fn from(value: GeneInfosFinish) -> Self {
        Genehit {
            geneinfo: value,
            hit: None,
        }
    }
}
/// Final informations of gene, derivated from [GeneInfos].
#[derive(Clone, Debug, Serialize)]
pub(crate) struct GeneInfosFinish {
    pub(crate) gene: Genename,
    pub(crate) chromosome: String,
    strand: Strand,
    start: Position,
    end: Position,
    pub(crate) length: u64,
    #[serde(rename = "ratio average reads length / gene length")]
    pub(crate) readscoverage: f32,
    pub(crate) reads: usize,
    pub(crate) matchpos: String,
    #[serde(rename = "reads full length")]
    pub(crate) readsfull: usize,
    pub(crate) reads100: usize,
    #[serde(rename = "reads perfect match")]
    pub(crate) reads100m: usize,
    #[serde(rename = "phred-dependant reads perfect match")]
    pub(crate) realreads100m: f32,
    #[serde(skip_serializing)]
    pub(crate) phredscore: Phred,
    #[serde(rename = "coverageatleastX")]
    pub(crate) coveragex: usize,
    pub(crate) status: OkStatus,
}
impl Positionstrand for GeneInfosFinish {
    /// Returns the getpositionend.
    fn getpositionend(&self) -> &Position {
        &self.end
    }
    /// Returns the getpositionstart.
    fn getpositionstart(&self) -> &Position {
        &self.start
    }
    /// Returns the getstrand.
    fn getstrand(&self) -> &Strand {
        &self.strand
    }
    /// Sets the position end.
    fn setpositionend(&mut self, end: Position) -> Result<()> {
        if &end < self.getpositionstart() {
            return Err(MyError("Invalid position".to_string()));
        }
        self.end = end;
        self.length = self.end.length(&self.start);
        Ok(())
    }
    /// Sets the position start.
    fn setpositionstart(&mut self, start: Position) -> Result<()> {
        if &start > self.getpositionend() {
            return Err(MyError("Invalid position".to_string()));
        }
        self.start = start;
        Ok(())
    }
    /// Sets the strand.
    fn setstrand(&mut self, strand: Strand) {
        self.strand = strand;
    }
}
impl GenesList for GeneInfosFinish {
    /// Returns the getgene.
    fn getgene(&self) -> &Genename {
        &self.gene
    }

    /// Returns the getchromosome.
    fn getchromosome(&self) -> &str {
        &self.chromosome
    }
    /// Sets the gene.
    fn setgene(&mut self, gene: Genename) {
        self.gene = gene;
    }
    /// Sets the chromosome.
    fn setchromosome(&mut self, chromosome: String) {
        self.chromosome = chromosome;
    }

    /// Returns the getstatus.
    fn getstatus(&self) -> &OkStatus {
        &self.status
    }

    /// Updates the validation status of the gene.
    fn alterstatus(&mut self, status: OkStatus) {
        self.status = status;
    }
    /// Returns the getstart.
    fn getstart(&self) -> &Position {
        &self.start
    }
    /// Returns the getend.
    fn getend(&self) -> &Position {
        &self.end
    }
}
impl Ord for dyn GenesList {
    /// Compares this value with another for total ordering.
    fn cmp(&self, other: &Self) -> std::cmp::Ordering {
        if self.eq(other) {
            return Equal;
        }
        match self.getchromosome().cmp(other.getchromosome()) {
            core::cmp::Ordering::Equal => {}
            ord => return ord,
        }
        match self.getstart().cmp(other.getstart()) {
            core::cmp::Ordering::Equal => {}
            ord => return ord,
        }
        match self.getend().cmp(other.getend()) {
            core::cmp::Ordering::Equal => {}
            ord => return ord,
        }
        std::cmp::Ordering::Equal
    }
}
impl PartialOrd for dyn GenesList {
    /// Returns the partial ordering of this value with another, if any.
    fn partial_cmp(&self, other: &Self) -> Option<std::cmp::Ordering> {
        Some(self.cmp(other))
    }
}
impl PartialEq for dyn GenesList {
    /// Tests whether this value equals another.
    fn eq(&self, other: &Self) -> bool {
        self.getgene() == other.getgene()
    }
}
impl Eq for dyn GenesList {}
impl From<GeneInfosFinish> for GeneInfos {
    /// Converts a value of another type into this type.
    fn from(value: GeneInfosFinish) -> Self {
        GeneInfos {
            gene: value.gene,
            chromosome: value.chromosome,
            strand: value.strand,
            start: value.start,
            end: value.end,
            status: value.status,
        }
    }
}
impl GeneInfosFinish {
    #[allow(clippy::too_many_arguments)]
    /// Creates a new instance.
    pub(crate) fn new(
        gene: GeneInfos,
        reads: usize,
        readsfull: usize,
        matchpos: Option<String>,
        reads100: usize,
        reads100m: usize,
        realreads100m: f32,
        readscoverage: f32,
        phredscore: Vec<Vec<u8>>,
        coveragex: usize,
    ) -> Self {
        GeneInfosFinish {
            gene: gene.gene.clone(),
            chromosome: gene.chromosome.clone(),
            strand: gene.strand.clone(),
            length: gene.getlength(),
            start: gene.start,
            end: gene.end,
            reads,
            matchpos: matchpos.unwrap_or(String::from("N/A")),
            readsfull,
            reads100,
            reads100m,
            realreads100m,
            phredscore: Phred::new(phredscore),
            readscoverage,
            coveragex,
            status: gene.status,
        }
    }
    /// Creates a default (empty) finished gene entry for a gene.
    pub(crate) fn make_default(gene: GeneInfos) -> Self {
        Self::new(gene, 0, 0, None, 0, 0, 0f32, 0.0, Vec::new(), 0)
    }
    /// Returns whether this finished gene entry is a default placeholder.
    pub(crate) fn isdefault(&self) -> bool {
        self.reads + self.readsfull + self.reads100 + self.reads100m == 0
            && self.status.getstatus().isunknown()
    }
}
impl Ord for GeneInfosFinish {
    /// Compares this value with another for total ordering.
    fn cmp(&self, other: &Self) -> Ordering {
        let a: &dyn GenesList = self;
        let b: &dyn GenesList = other;
        if a.eq(b) { Equal } else { a.cmp(b) }
    }
}
impl PartialOrd for GeneInfosFinish {
    /// Returns the partial ordering of this value with another, if any.
    fn partial_cmp(&self, other: &Self) -> Option<Ordering> {
        Some(self.cmp(other))
    }
}
impl PartialEq for GeneInfosFinish {
    /// Tests whether this value equals another.
    fn eq(&self, other: &Self) -> bool {
        let a: &dyn GenesList = self;
        let b: &dyn GenesList = other;
        a.eq(b)
    }
}
impl Eq for GeneInfosFinish {}
#[serde_as]
#[derive(Clone, Debug, PartialEq, Eq, Deserialize, Hash)]
/// Fake locus information (from parsing the locus)
pub(crate) struct FakeLocusinfo {
    pub(crate) locus: Locus,
    //#[serde_as(as = "DefaultOnError<Option<DisplayFromStr>>")]
    #[serde(default)]
    pub(crate) haplotype: Option<Haplotype>,
    //#[serde_as(as = "DefaultOnError<Option<DisplayFromStr>>")]
    #[serde(default)]
    pub(crate) contig: Option<String>,
    // #[serde_as(as = "DefaultOnError<Option<DisplayFromStr>>")]
    #[serde(default)]
    pub(crate) start: Option<Position>,
    // #[serde_as(as = "DefaultOnError<Option<DisplayFromStr>>")]
    #[serde(default)]
    pub(crate) end: Option<Position>,
    #[serde(skip)]
    pub(crate) strand: Strand,
    // #[serde_as(as = "DefaultOnError<Option<DisplayFromStr>>")]
    #[serde(default)]
    pub(crate) status: Option<OkStatus>,
}
impl From<LocusInfos> for FakeLocusinfo {
    /// Converts a value of another type into this type.
    fn from(value: LocusInfos) -> Self {
        FakeLocusinfo {
            locus: value.locusinfo.locus,
            haplotype: Some(value.locusinfo.haplo),
            contig: Some(value.contig),
            start: Some(value.start),
            end: Some(value.end),
            strand: value.strand,
            status: None,
        }
    }
}
impl FakeLocusinfo {
    /// Creates a new instance.
    pub(crate) fn new(
        locus: Locus,
        haplotype: Option<Haplotype>,
        contig: Option<String>,
        start: Option<Position>,
        end: Option<Position>,
        strand: Option<Strand>,
        okstatus: Option<OkStatus>,
    ) -> Self {
        FakeLocusinfo {
            locus,
            haplotype,
            contig,
            start,
            end,
            strand: strand.unwrap_or(Strand::Unknown),
            status: okstatus,
        }
    }
    /// Returns whether the locus entry still needs automatic detection.
    pub(crate) fn checkauto(&self) -> bool {
        self.contig
            .as_ref()
            .is_some_and(|p| p.eq_ignore_ascii_case("auto"))
    }
    /// Resets the entry to auto mode if it was marked as such.
    pub(crate) fn checkandresetifauto(&mut self) {
        if self.checkauto() {
            self.contig = None;
        }
    }
    /// Converts the CSV entry into a validated `LocusInfos`.
    pub(crate) fn intoloc(self) -> io::Result<LocusInfos> {
        match (&self.contig, self.start, self.end) {
            (Some(a), Some(b), Some(c)) if !self.checkauto() => {
                let mut n = LocusInfos::new(
                    self.locus,
                    self.haplotype.unwrap_or_default(),
                    a.clone(),
                    b,
                    c,
                    self.strand,
                );
                n.getcorrectstrand();
                Ok(n)
            }
            _ => Err(io::Error::new(
                io::ErrorKind::InvalidInput,
                "No assembly given with auto locus",
            )),
        }
    }
}
#[derive(Clone, Debug, PartialEq, Eq, Deserialize, Hash)]
#[repr(C)]
/// Locus informations
pub(crate) struct LocusInfos {
    pub(crate) locusinfo: LocusHaplo,
    pub(crate) contig: String,
    start: Position,
    end: Position,
    #[serde(skip)]
    strand: Strand,
    #[serde(skip_deserializing)]
    pub(crate) status: OkStatus,
}
impl Positionstrand for LocusInfos {
    /// Returns the getpositionend.
    fn getpositionend(&self) -> &Position {
        &self.end
    }
    /// Returns the getpositionstart.
    fn getpositionstart(&self) -> &Position {
        &self.start
    }
    /// Returns the getstrand.
    fn getstrand(&self) -> &Strand {
        &self.strand
    }
    /// Sets the end of position.
    fn setpositionend(&mut self, end: Position) -> Result<()> {
        if &end < self.getpositionstart() {
            return Err(MyError("Invalid position".to_string()));
        }
        self.end = end;
        Ok(())
    }
    /// Sets the start position.
    fn setpositionstart(&mut self, start: Position) -> Result<()> {
        if &start > self.getpositionend() {
            return Err(MyError("Invalid position".to_string()));
        }
        self.start = start;
        Ok(())
    }
    /// Sets the strand.
    fn setstrand(&mut self, strand: Strand) {
        self.strand = strand;
    }
}
impl Serialize for LocusInfos {
    /// Serializes the value with the given serializer.
    fn serialize<S>(&self, serializer: S) -> Result<S::Ok, S::Error>
    where
        S: serde::Serializer,
    {
        let mut new = self.clone();
        if new.strand.isrev() {
            (new.start, new.end) = (self.end, self.start)
        };
        let mut se = serializer.serialize_struct("LocusInfos", 6)?;
        se.serialize_field("locus", &new.locusinfo.locus)?;
        se.serialize_field("haplotype", &new.locusinfo.haplo)?;
        se.serialize_field("contig", &new.contig)?;
        se.serialize_field("start", &new.start)?;
        se.serialize_field("end", &new.end)?;
        se.serialize_field("status", &new.status)?;
        se.end()
    }
}
impl Ord for LocusInfos {
    /// Compares this value with another for total ordering.
    fn cmp(&self, other: &Self) -> std::cmp::Ordering {
        if self.eq(other) {
            return Equal;
        }
        self.locusinfo.cmp(&other.locusinfo)
    }
}
impl PartialOrd for LocusInfos {
    /// Returns the partial ordering of this value with another, if any.
    fn partial_cmp(&self, other: &Self) -> Option<std::cmp::Ordering> {
        Some(self.cmp(other))
    }
}
/// Informations for each position before calculation
#[derive(Debug, Clone, Serialize, Deserialize, Default)]
pub(crate) struct HashMapinfo {
    pub(crate) locuspos: Position,
    pub(crate) position: Position,
    pub(crate) map60: usize,
    pub(crate) map1: usize,
    pub(crate) map0: usize,
    #[serde(
        serialize_with = "globalmismatch",
        deserialize_with = "globaldemismatch"
    )]
    pub(crate) globalmismatch: Option<usize>,
    pub(crate) overlaps: usize,
    pub(crate) secondary: usize,
    pub(crate) supplementary: usize,
    pub(crate) total: usize,
    pub(crate) mismatches: usize,
    pub(crate) misalign: usize,
    #[serde(serialize_with = "qualcheck", deserialize_with = "qualdecheck")]
    pub(crate) qual: Option<usize>,
    #[serde(rename = "primary-softclips")]
    pub(crate) psoftclips: f32,
    #[serde(rename = "other-softclips")]
    pub(crate) osoftclips: f32,
}
/// Serde serializer helper for the optional quality value.
fn qualcheck<S>(num: &Option<usize>, s: S) -> Result<S::Ok, S::Error>
where
    S: serde::Serializer,
{
    match num {
        Some(d) => s.serialize_u64((*d).try_into().unwrap_or_default()),
        _ => s.serialize_str("NC"),
    }
}
/// Serde deserializer helper for the optional quality value.
fn qualdecheck<'a, S>(s: S) -> Result<Option<usize>, S::Error>
where
    S: serde::Deserializer<'a>,
{
    let f: &str = serde::Deserialize::deserialize(s)?;
    match f.parse::<usize>() {
        Ok(a) => Ok(Some(a)),
        Err(_) if f.trim().eq_ignore_ascii_case("NC") || f.trim().eq_ignore_ascii_case("N/A") => {
            Ok(None)
        }
        Err(_) => Err(serde::de::Error::invalid_value(
            de::Unexpected::Option,
            &"Option<usize>",
        )),
    }
}
impl PartialEq for HashMapinfo {
    /// Tests whether this value equals another.
    fn eq(&self, other: &Self) -> bool {
        self.position == other.position
    }
}
impl Eq for HashMapinfo {}
impl HashMapinfo {
    /// Returns the maximum per-position counter value.
    pub(crate) fn getmaxvalue(&self) -> usize {
        let elem = [
            self.map0,
            self.map1,
            self.overlaps,
            self.secondary,
            self.supplementary,
        ];
        elem.into_iter().max().unwrap_or(self.overlaps)
    }
    /// Get counted secondary alignments
    #[allow(unused)]
    pub(crate) fn getsecondary(&self) -> usize {
        self.secondary.add(self.supplementary)
    }
    /// Get all secondary alignments (even PCR duplicate...), None if fails
    pub(crate) fn getfullsecondary(&self) -> Option<usize> {
        self.total.checked_sub(self.gettotalmap())
    }
    /// Get the number of primary reads
    pub(crate) fn gettotalmap(&self) -> usize {
        self.map0 + self.map1 + self.map60
    }
    /// Get the number of primary reads **(except map0)**
    #[allow(dead_code)]
    pub(crate) fn gettotalscore(&self) -> usize {
        self.map1 + self.map60
    }
}
impl PartialOrd for HashMapinfo {
    /// Returns the partial ordering of this value with another, if any.
    fn partial_cmp(&self, other: &Self) -> Option<std::cmp::Ordering> {
        Some(self.cmp(other))
    }
}
impl Ord for HashMapinfo {
    /// Compares this value with another for total ordering.
    fn cmp(&self, other: &Self) -> std::cmp::Ordering {
        if self.eq(other) {
            return Equal;
        }
        self.position.cmp(&other.position)
    }
}
impl HashMapinfo {
    /// Creates a default per-position info entry.
    pub(crate) fn smalldefault(locuspos: Position, position: Position) -> Self {
        HashMapinfo {
            locuspos,
            position,
            map60: usize::default(),
            map1: usize::default(),
            map0: usize::default(),
            globalmismatch: None,
            secondary: usize::default(),
            supplementary: usize::default(),
            overlaps: usize::default(),
            mismatches: usize::default(),
            misalign: usize::default(),
            qual: None,
            psoftclips: 0f32,
            osoftclips: 0f32,
            total: usize::default(),
        }
    }
    #[allow(dead_code, clippy::too_many_arguments)]
    /// Creates a new instance.
    pub(crate) fn new(
        locuspos: Position,
        position: Position,
        map60: usize,
        map1: usize,
        map0: usize,
        secondary: usize,
        supplementary: usize,
        total: usize,
        globalmismatch: Option<usize>,
        overlaps: usize,
        mismatches: usize,
        misalign: usize,
        qual: Option<usize>,
        psoftclips: f32,
        osoftclips: f32,
    ) -> Self {
        HashMapinfo {
            locuspos,
            position,
            map60,
            map1,
            map0,
            total,
            globalmismatch,
            secondary,
            supplementary,
            overlaps,
            mismatches,
            misalign,
            qual,
            psoftclips,
            osoftclips,
        }
    }
}
/// Serde serializer helper for the optional global mismatch value.
fn globalmismatch<S>(num: &Option<usize>, s: S) -> Result<S::Ok, S::Error>
where
    S: serde::Serializer,
{
    match num {
        Some(num) => {
            let val = *num as f32 / crate::GLOBALMISMATCHFLOATING as f32;
            s.collect_str(&format!("{val}"))
        }
        _ => s.serialize_str("NC"),
    }
}
/// Serde deserializer helper for the optional global mismatch value.
fn globaldemismatch<'a, S>(s: S) -> Result<Option<usize>, S::Error>
where
    S: serde::Deserializer<'a>,
{
    let f: &str = serde::Deserialize::deserialize(s)?;
    match f.parse::<f32>() {
        Ok(a) => {
            let val = a * (crate::GLOBALMISMATCHFLOATING as f32);
            Ok(Some(val.round() as usize))
        }
        Err(_) if f.trim().eq_ignore_ascii_case("NC") || f.trim().eq_ignore_ascii_case("N/A") => {
            Ok(None)
        }
        Err(_) => Err(serde::de::Error::invalid_value(
            de::Unexpected::Option,
            &"Option<usize>",
        )),
    }
}
