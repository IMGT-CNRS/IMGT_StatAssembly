//! BED file parsing and analysis
//! Made with Mistral AI, approved by authors
#![allow(unused)]
use crate::r#struct::GenesList;
use crate::r#struct::Positionstrand;
use crate::r#struct::Strand;
use std::fmt;
use std::fs;
use std::path::Path;

/// Type de résultat standard de la bibliothèque BED.
pub type BedResult<T> = Result<T, BedError>;

/// Erreur retournée par les opérations de la bibliothèque BED.
///
/// Aucune fonction de cette bibliothèque ne panique : toute entrée
/// invalide est signalée par une valeur `BedError`.
#[derive(Debug)]
pub struct BedError {
    pub kind: BedErrorKind,
}

/// Nature de l'erreur.
#[derive(Debug)]
pub enum BedErrorKind {
    /// `chrom_start` supérieur à `chrom_end`.
    InvalidInterval { start: u64, end: u64 },
    /// Score hors de la plage autorisée (0 à 1000).
    ScoreOutOfRange(u32),
    /// La région épaisse est incohérente (début supérieur à la fin).
    InvalidThickRegion { start: u64, end: u64 },
    /// `block_sizes` et `block_starts` de longueurs différentes.
    BlockLengthMismatch { sizes: usize, starts: usize },
    /// Ligne BED mal formée. `line` vaut `Some(n)` lorsque l'erreur
    /// provient d'un fichier complet (numéro de ligne 1-based).
    Parse {
        line: Option<usize>,
        message: String,
    },
    /// Erreur d'entrée/sortie lors de la lecture ou de l'écriture d'un fichier.
    Io(std::io::Error),
}
/// Generate BED records from GenesList
pub(crate) fn generatebed<T: GenesList + Positionstrand>(entry: &[T]) -> BedResult<Vec<BedRecord>> {
    let mut start = Vec::with_capacity(entry.len());
    for elem in entry {
        let mut bed = BedRecord::new(
            elem.getchromosome(),
            elem.getstart().getobasedpos(),
            elem.getend().getobasedpos(),
        )?;
        bed.set_name(elem.getgene().to_string());
        let color = match elem.getgene().name.chars().skip(3).take(1).next() {
            Some('V') => "0,238,0",
            Some('D') => "0,0,228",
            Some('J') => "255,228,0",
            Some(_) => "0,153,250",
            None => {
                return Err(BedError {
                    kind: BedErrorKind::Parse {
                        line: None,
                        message: "Invalid gene type".to_string(),
                    },
                });
            }
        };
        bed.set_item_rgb(color);
        bed.set_thick(bed.chrom_start, bed.chrom_end);
        bed.set_strand(elem.getstrand().clone());
        start.push(bed);
    }
    Ok(start)
}
/// Write BED record to a writer
pub(crate) fn writebedtofile<T>(beds: &[BedRecord], writer: &mut T) -> std::io::Result<()>
where
    T: std::io::Write,
{
    for r in beds {
        let end = if Some(r) == beds.last() { "" } else { "\n" };
        writer.write_all(format!("{}{}", r, end).as_bytes())?
    }
    writer.flush()?;
    Ok(())
}
impl BedError {
    /// Attache un numéro de ligne (1-based) à une erreur d'analyse.
    fn at_line(mut self, n: usize) -> Self {
        if let BedErrorKind::Parse { line, .. } = &mut self.kind {
            *line = Some(n);
        }
        self
    }
}

impl fmt::Display for BedError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match &self.kind {
            BedErrorKind::InvalidInterval { start, end } => write!(
                f,
                "intervalle invalide : début ({start}) supérieur à la fin ({end})"
            ),
            BedErrorKind::ScoreOutOfRange(s) => {
                write!(f, "score hors plage : {s} (attendu entre 0 et 1000)")
            }
            BedErrorKind::InvalidThickRegion { start, end } => write!(
                f,
                "région épaisse invalide : début ({start}) supérieur à la fin ({end})"
            ),
            BedErrorKind::BlockLengthMismatch { sizes, starts } => write!(
                f,
                "blocs incohérents : {sizes} taille(s) pour {starts} position(s) de début"
            ),
            BedErrorKind::Parse { line, message } => match line {
                Some(n) => write!(f, "ligne {n} : {message}"),
                None => write!(f, "{message}"),
            },
            BedErrorKind::Io(e) => write!(f, "erreur d'entrée/sortie : {e}"),
        }
    }
}

impl std::error::Error for BedError {
    fn source(&self) -> Option<&(dyn std::error::Error + 'static)> {
        match &self.kind {
            BedErrorKind::Io(e) => Some(e),
            _ => None,
        }
    }
}

impl From<std::io::Error> for BedError {
    fn from(e: std::io::Error) -> Self {
        BedError {
            kind: BedErrorKind::Io(e),
        }
    }
}

/// Représente un élément (ligne) d'un fichier BED.
///
/// Coordonnées 0-based, half-open (convention BED standard) :
/// la base `chrom_start` est incluse, la base `chrom_end` est exclue.
///
/// Champs optionnels : au-delà des 3 premiers champs obligatoires,
/// un élément BED peut contenir jusqu'à 9 champs supplémentaires.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct BedRecord {
    /// Champ 1 (obligatoire) : nom du chromosome ou du contig.
    pub chrom: String,
    /// Champ 2 (obligatoire) : position de début (0-based, incluse).
    pub chrom_start: u64,
    /// Champ 3 (obligatoire) : position de fin (0-based, exclue).
    pub chrom_end: u64,
    /// Champ 4 : nom de l'élément ("." si absent).
    pub name: String,
    /// Champ 5 : score entre 0 et 1000 (absent si `None`).
    pub score: Option<u16>,
    /// Champ 6 : brin : '+', '-' ou '.'.
    pub strand: Strand,
    /// Champ 7 : début de la région épaisse (absent si `None`).
    pub thick_start: Option<u64>,
    /// Champ 8 : fin de la région épaisse (absent si `None`).
    pub thick_end: Option<u64>,
    /// Champ 9 : couleur RGB, ex. "255,0,0" (absente si `None`).
    pub item_rgb: Option<String>,
    /// Champ 10 : nombre de blocs (exons).
    pub block_count: Option<u32>,
    /// Champ 11 : tailles des blocs séparées par des virgules.
    pub block_sizes: Option<Vec<u64>>,
    /// Champ 12 : positions de début des blocs relatives à chrom_start.
    pub block_starts: Option<Vec<u64>>,
}

impl BedRecord {
    /// Crée un nouvel élément BED avec les trois champs obligatoires.
    ///
    /// Retourne `BedErrorKind::InvalidInterval` si `chrom_start > chrom_end`.
    pub fn new(chrom: impl Into<String>, chrom_start: u64, chrom_end: u64) -> BedResult<Self> {
        if chrom_start > chrom_end {
            return Err(BedError {
                kind: BedErrorKind::InvalidInterval {
                    start: chrom_start,
                    end: chrom_end,
                },
            });
        }
        Ok(BedRecord {
            chrom: chrom.into(),
            chrom_start,
            chrom_end,
            name: ".".to_string(),
            score: None,
            strand: Strand::Unknown,
            thick_start: None,
            thick_end: None,
            item_rgb: None,
            block_count: None,
            block_sizes: None,
            block_starts: None,
        })
    }

    /// Modifie le nom de l'élément (champ 4).
    pub fn set_name(&mut self, name: impl Into<String>) -> &mut Self {
        self.name = name.into();
        self
    }

    /// Modifie le score (champ 5). Retourne `BedErrorKind::ScoreOutOfRange`
    /// si le score dépasse 1000.
    pub fn set_score(&mut self, score: u16) -> BedResult<&mut Self> {
        if score > 1000 {
            return Err(BedError {
                kind: BedErrorKind::ScoreOutOfRange(score as u32),
            });
        }
        self.score = Some(score);
        Ok(self)
    }

    /// Modifie le brin (champ 6).
    pub fn set_strand(&mut self, strand: Strand) -> &mut Self {
        self.strand = strand;
        self
    }

    /// Modifie la région épaisse (champs 7 et 8). Retourne
    /// `BedErrorKind::InvalidThickRegion` si `start > end`.
    pub fn set_thick(&mut self, start: u64, end: u64) -> BedResult<&mut Self> {
        if start > end {
            return Err(BedError {
                kind: BedErrorKind::InvalidThickRegion { start, end },
            });
        }
        self.thick_start = Some(start);
        self.thick_end = Some(end);
        Ok(self)
    }

    /// Modifie la couleur RGB (champ 9).
    pub fn set_item_rgb(&mut self, rgb: impl Into<String>) -> &mut Self {
        self.item_rgb = Some(rgb.into());
        self
    }

    /// Modifie les blocs (champs 10, 11 et 12). Retourne
    /// `BedErrorKind::BlockLengthMismatch` si les deux vecteurs n'ont pas
    /// la même longueur.
    pub fn set_blocks(&mut self, sizes: Vec<u64>, starts: Vec<u64>) -> BedResult<&mut Self> {
        if sizes.len() != starts.len() {
            return Err(BedError {
                kind: BedErrorKind::BlockLengthMismatch {
                    sizes: sizes.len(),
                    starts: starts.len(),
                },
            });
        }
        self.block_count = Some(sizes.len() as u32);
        self.block_sizes = Some(sizes);
        self.block_starts = Some(starts);
        Ok(self)
    }

    /// Modifie directement les coordonnées de l'élément. Retourne
    /// `BedErrorKind::InvalidInterval` si `chrom_start > chrom_end`.
    pub fn set_interval(&mut self, chrom_start: u64, chrom_end: u64) -> BedResult<&mut Self> {
        if chrom_start > chrom_end {
            return Err(BedError {
                kind: BedErrorKind::InvalidInterval {
                    start: chrom_start,
                    end: chrom_end,
                },
            });
        }
        self.chrom_start = chrom_start;
        self.chrom_end = chrom_end;
        Ok(self)
    }

    /// Longueur de l'élément en paires de bases.
    pub fn length(&self) -> u64 {
        self.chrom_end - self.chrom_start
    }

    /// Sérialise l'élément en une ligne de fichier BED (sans le retour à la ligne).
    pub fn to_bed_line(&self) -> String {
        let mut fields: Vec<String> = vec![
            self.chrom.clone(),
            self.chrom_start.to_string(),
            self.chrom_end.to_string(),
        ];

        // Les champs 4 à 12 ne sont écrits que si au moins l'un d'entre eux
        // est renseigné, conformément à la pratique courante.
        let has_optional = self.name != "."
            || self.score.is_some()
            || self.strand != Strand::Unknown
            || self.thick_start.is_some()
            || self.item_rgb.is_some()
            || self.block_count.is_some();

        if has_optional {
            fields.push(self.name.clone());

            let has_after_score = self.strand != Strand::Unknown
                || self.thick_start.is_some()
                || self.item_rgb.is_some()
                || self.block_count.is_some();

            if has_after_score || self.score.is_some() {
                fields.push(match self.score {
                    Some(s) => s.to_string(),
                    None => ".".to_string(),
                });

                let has_after_strand = self.thick_start.is_some()
                    || self.item_rgb.is_some()
                    || self.block_count.is_some();

                if has_after_strand || self.strand != Strand::Unknown {
                    fields.push(self.strand.tobedstring());

                    let has_after_thick = self.item_rgb.is_some() || self.block_count.is_some();

                    if has_after_thick || self.thick_start.is_some() {
                        fields.push(match self.thick_start {
                            Some(t) => t.to_string(),
                            None => ".".to_string(),
                        });
                        fields.push(match self.thick_end {
                            Some(t) => t.to_string(),
                            None => ".".to_string(),
                        });

                        if self.block_count.is_some() || self.item_rgb.is_some() {
                            fields.push(match &self.item_rgb {
                                Some(rgb) => rgb.clone(),
                                None => ".".to_string(),
                            });

                            if let Some(count) = self.block_count {
                                let sizes = self
                                    .block_sizes
                                    .as_ref()
                                    .map(|v| {
                                        v.iter()
                                            .map(|x| x.to_string())
                                            .collect::<Vec<_>>()
                                            .join(",")
                                    })
                                    .unwrap_or_else(|| ".".to_string());
                                let starts = self
                                    .block_starts
                                    .as_ref()
                                    .map(|v| {
                                        v.iter()
                                            .map(|x| x.to_string())
                                            .collect::<Vec<_>>()
                                            .join(",")
                                    })
                                    .unwrap_or_else(|| ".".to_string());
                                fields.push(count.to_string());
                                fields.push(sizes);
                                fields.push(starts);
                            }
                        }
                    }
                }
            }
        }

        fields.join("\t")
    }

    /// Analyse une ligne de fichier BED en un élément.
    pub fn from_bed_line(line: &str) -> BedResult<Self> {
        let parse_err = |message: String| BedError {
            kind: BedErrorKind::Parse {
                line: None,
                message,
            },
        };

        let fields: Vec<&str> = line.trim_end_matches(['\n', '\r']).split('\t').collect();
        if fields.len() < 3 {
            return Err(parse_err(format!(
                "au moins 3 champs requis, {} fournis",
                fields.len()
            )));
        }

        let chrom = fields[0].to_string();
        let chrom_start: u64 = fields[1]
            .parse()
            .map_err(|_| parse_err(format!("chrom_start invalide : '{}'", fields[1])))?;
        let chrom_end: u64 = fields[2]
            .parse()
            .map_err(|_| parse_err(format!("chrom_end invalide : '{}'", fields[2])))?;

        let mut rec = BedRecord::new(chrom, chrom_start, chrom_end)?;

        if fields.len() > 3 {
            rec.name = fields[3].to_string();
        }
        if fields.len() > 4 && fields[4] != "." {
            let score: u32 = fields[4]
                .parse()
                .map_err(|_| parse_err(format!("score invalide : '{}'", fields[4])))?;
            rec.set_score(
                u16::try_from(score)
                    .map_err(|_| parse_err(format!("score invalide : '{}'", fields[4])))?,
            )?;
        }
        if fields.len() > 5 {
            rec.strand = Strand::bedparsing(fields[5])?;
        }
        if fields.len() > 7 {
            let ts =
                if fields[6] == "." {
                    None
                } else {
                    Some(fields[6].parse().map_err(|_| {
                        parse_err(format!("thick_start invalide : '{}'", fields[6]))
                    })?)
                };
            let te = if fields[7] == "." {
                None
            } else {
                Some(
                    fields[7]
                        .parse()
                        .map_err(|_| parse_err(format!("thick_end invalide : '{}'", fields[7])))?,
                )
            };
            match (ts, te) {
                (Some(a), Some(b)) => {
                    rec.set_thick(a, b)?;
                }
                (ts_opt, te_opt) => {
                    rec.thick_start = ts_opt;
                    rec.thick_end = te_opt;
                }
            }
        }
        if fields.len() > 8 && fields[8] != "." {
            rec.item_rgb = Some(fields[8].to_string());
        }
        if fields.len() > 11 {
            if fields[9] != "." {
                rec.block_count =
                    Some(fields[9].parse().map_err(|_| {
                        parse_err(format!("block_count invalide : '{}'", fields[9]))
                    })?);
            }
            let sizes = if fields[10] == "." {
                None
            } else {
                Some(
                    fields[10]
                        .split(',')
                        .map(|x| {
                            x.parse::<u64>()
                                .map_err(|_| parse_err(format!("block_sizes invalide : '{x}'")))
                        })
                        .collect::<BedResult<Vec<u64>>>()?,
                )
            };
            let starts = if fields[11] == "." {
                None
            } else {
                Some(
                    fields[11]
                        .split(',')
                        .map(|x| {
                            x.parse::<u64>()
                                .map_err(|_| parse_err(format!("block_starts invalide : '{x}'")))
                        })
                        .collect::<BedResult<Vec<u64>>>()?,
                )
            };
            match (sizes, starts) {
                (Some(s), Some(t)) => {
                    rec.set_blocks(s, t)?;
                }
                (sizes_opt, starts_opt) => {
                    rec.block_sizes = sizes_opt;
                    rec.block_starts = starts_opt;
                }
            }
        }

        Ok(rec)
    }
}

impl fmt::Display for BedRecord {
    /// Affiche l'élément sous forme de ligne BED (sans retour à la ligne final).
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        write!(f, "{}", self.to_bed_line())
    }
}

/// Représente un fichier BED complet : en-tête optionnel et liste d'éléments.
#[derive(Debug, Clone, Default)]
pub struct BedFile {
    /// Lignes d'en-tête (track, browser, commentaires) précédant les données.
    pub header: Vec<String>,
    /// Éléments (lignes de données) du fichier.
    pub records: Vec<BedRecord>,
}

impl BedFile {
    /// Crée un fichier BED vide.
    pub fn new() -> Self {
        BedFile::default()
    }

    /// Ajoute une ligne d'en-tête (track, browser, etc.).
    pub fn add_header_line(&mut self, line: impl Into<String>) -> &mut Self {
        self.header.push(line.into());
        self
    }

    /// Ajoute un élément à la fin du fichier.
    pub fn push(&mut self, record: BedRecord) -> &mut Self {
        self.records.push(record);
        self
    }

    /// Modifie l'élément à l'index donné et retourne une référence mutable vers celui-ci.
    pub fn get_mut(&mut self, index: usize) -> Option<&mut BedRecord> {
        self.records.get_mut(index)
    }

    /// Supprime l'élément à l'index donné.
    pub fn remove(&mut self, index: usize) -> Option<BedRecord> {
        if index < self.records.len() {
            Some(self.records.remove(index))
        } else {
            None
        }
    }

    /// Écrit le fichier BED sur disque.
    pub fn write<P: AsRef<Path>>(&self, path: P) -> BedResult<()> {
        fs::write(path, self.to_string()).map_err(BedError::from)
    }

    /// Lit un fichier BED depuis le disque.
    pub fn read<P: AsRef<Path>>(path: P) -> BedResult<Self> {
        let content = fs::read_to_string(path).map_err(BedError::from)?;
        Self::parse(&content)
    }

    /// Analyse un contenu BED complet (en-tête + données). Les erreurs
    /// d'analyse indiquent le numéro de ligne concerné (1-based).
    pub fn parse(content: &str) -> BedResult<Self> {
        let mut bed = BedFile::new();
        for (i, line) in content.lines().enumerate() {
            if line.is_empty() {
                continue;
            }
            if line.starts_with("track") || line.starts_with("browser") || line.starts_with('#') {
                bed.header.push(line.to_string());
            } else {
                let rec = BedRecord::from_bed_line(line).map_err(|e| e.at_line(i + 1))?;
                bed.records.push(rec);
            }
        }
        Ok(bed)
    }
}

impl fmt::Display for BedFile {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        let mut out = String::new();
        for line in &self.header {
            out.push_str(line);
            out.push('\n');
        }
        for rec in &self.records {
            out.push_str(&rec.to_bed_line());
            out.push('\n');
        }
        write!(f, "{}", out)
    }
}

#[cfg(test)]
#[allow(clippy::unwrap_used)]
#[allow(clippy::expect_used)]
mod tests {
    use super::*;

    #[test]
    fn test_new_and_modify() {
        let mut rec = BedRecord::new("chr1", 100, 200).unwrap();
        rec.set_name("geneA").set_strand(Strand::Plus);
        rec.set_score(900).unwrap();
        assert_eq!(rec.length(), 100);
        assert_eq!(rec.to_bed_line(), "chr1\t100\t200\tgeneA\t900\t+");
    }

    #[test]
    fn test_invalid_interval_is_an_error_not_a_panic() {
        let res = BedRecord::new("chr1", 300, 200);
        assert!(matches!(
            res.unwrap_err().kind,
            BedErrorKind::InvalidInterval {
                start: 300,
                end: 200
            }
        ));
    }

    #[test]
    fn test_score_out_of_range_is_an_error() {
        let mut rec = BedRecord::new("chr1", 0, 10).unwrap();
        assert!(matches!(
            rec.set_score(1001).unwrap_err().kind,
            BedErrorKind::ScoreOutOfRange(1001)
        ));
    }

    #[test]
    fn test_full_record_with_blocks() {
        let mut rec = BedRecord::new("chr2", 1000, 5000).unwrap();
        rec.set_name("exons");
        rec.set_blocks(vec![500, 300], vec![0, 3700]).unwrap();
        assert_eq!(
            rec.to_bed_line(),
            "chr2\t1000\t5000\texons\t.\t.\t.\t.\t.\t2\t500,300\t0,3700"
        );
    }

    #[test]
    fn test_block_length_mismatch_is_an_error() {
        let mut rec = BedRecord::new("chr1", 0, 100).unwrap();
        assert!(matches!(
            rec.set_blocks(vec![10], vec![0, 5]).unwrap_err().kind,
            BedErrorKind::BlockLengthMismatch {
                sizes: 1,
                starts: 2
            }
        ));
    }

    #[test]
    fn test_bed_file_roundtrip() {
        let mut bed = BedFile::new();
        bed.add_header_line("track name=\"test\"");
        let rec = BedRecord::new("chr1", 10, 20).unwrap();
        bed.push(rec);
        bed.get_mut(0).unwrap().set_name("a");
        let s = bed.to_string();
        let parsed = BedFile::parse(&s).unwrap();
        assert_eq!(parsed.header.len(), 1);
        assert_eq!(parsed.records.len(), 1);
        assert_eq!(parsed.records[0].name, "a");
    }

    #[test]
    fn test_parse_error_reports_line_number() {
        let content = "chr1\t100\t200\nchr1\tbad\t300\n";
        let err = BedFile::parse(content).unwrap_err();
        assert!(matches!(
            err.kind,
            BedErrorKind::Parse { line: Some(2), .. }
        ));
    }
}
