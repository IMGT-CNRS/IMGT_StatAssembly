use biobed::{BedError, BedErrorKind, BedRecord, BedRecords, BedResult};

use crate::r#struct::{GenesList, Positionstrand};

pub(crate) fn generatebed<T: GenesList + Positionstrand>(entry: &[T]) -> BedResult<BedRecords> {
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
        bed.set_item_rgb(color)?;
        bed.set_thick(bed.get_chrom_start(), bed.get_chrom_end())?;
        bed.set_strand(match elem.getstrand() {
            crate::r#struct::Strand::Plus => biobed::Strand::Plus,
            crate::r#struct::Strand::Minus => biobed::Strand::Minus,
            crate::r#struct::Strand::Unknown => biobed::Strand::Unknown,
        });
        start.push(bed);
    }
    let mut records = BedRecords::default();
    records.set(start);
    Ok(records)
}
