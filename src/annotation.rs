//! Shared position extraction for the engine and the standalone GFF3 converter.
use crate::io::reader;
use std::io::BufRead;

#[derive(Clone, Debug)]
pub struct Selection {
    pub feature: String,
    pub attribute: String,
    pub strip: String,
}

impl Default for Selection {
    fn default() -> Self {
        Self {
            feature: "gene".into(),
            attribute: "ID".into(),
            strip: String::new(),
        }
    }
}

impl Selection {
    pub fn validate(&self) -> Result<(), String> {
        if !matches!(self.feature.as_str(), "gene" | "mRNA" | "transcript") {
            return Err(
                "Choose gene, mRNA or transcript. Split CDS/exon rows need prior aggregation"
                    .into(),
            );
        }
        if self.attribute.is_empty() || self.attribute.contains([';', '=', ',']) {
            return Err("Expected one attribute name for --id-attr".into());
        }
        Ok(())
    }
}

#[derive(Clone, Copy, PartialEq, Debug, Default)]
pub enum Format {
    #[default]
    Classic,
    Gff3,
    Bed,
}

pub struct Position {
    pub chrom: String,
    pub id: String,
    pub start: i32,
    pub end: i32,
}
// Split attributes before decoding. A plus sign is literal in GFF3.
fn decode(raw: &str) -> Result<String, String> {
    if !raw.contains('%') {
        return Ok(raw.to_owned());
    }
    let mut bytes = raw.bytes();
    let mut out = Vec::with_capacity(raw.len());
    while let Some(b) = bytes.next() {
        if b == b'%' {
            let mut hex = || {
                bytes
                    .next()
                    .and_then(|v| (v as char).to_digit(16))
                    .ok_or("Malformed percent escape")
            };
            out.push((16 * hex()? + hex()?) as u8);
        } else {
            out.push(b);
        }
    }
    String::from_utf8(out).map_err(|_| "Invalid UTF-8 after percent decoding".into())
}

fn identifier(attributes: &str, opt: &Selection) -> Result<String, String> {
    let mut found = None;
    for field in attributes.split(';').filter(|s| !s.is_empty()) {
        let (key, value) = field
            .split_once('=')
            .ok_or("Expected GFF3 key=value attributes")?;
        if key == opt.attribute {
            if found.is_some() || value.contains(',') {
                return Err(format!("Ambiguous {} attribute", opt.attribute));
            }
            found = Some(value);
        }
    }
    let raw = found.ok_or_else(|| format!("Missing {} on {}", opt.attribute, opt.feature))?;
    let mut id = decode(raw)?;
    if !id.starts_with(&opt.strip) {
        return Err(format!("ID {id:?} lacks required prefix {:?}", opt.strip));
    }
    if !opt.strip.is_empty() {
        id.drain(..opt.strip.len());
    }
    valid_field(&id)?;
    if id.contains(',') {
        return Err("A comma in a gene ID is ambiguous in .tandem output".into());
    }
    Ok(id)
}

fn valid_field(value: &str) -> Result<(), String> {
    if value.is_empty()
        || value == "."
        || value.contains('&')
        || value.chars().any(|c| c.is_whitespace() || c.is_control())
    {
        return Err(format!("Invalid MCScanX identifier {value:?}"));
    }
    Ok(())
}

fn gff3(line: &str, opt: &Selection) -> Result<Option<Position>, String> {
    let mut fields = line.split('\t');
    let mut cols = [""; 9];
    for col in &mut cols {
        *col = fields
            .next()
            .ok_or("Expected nine tab-separated GFF3 columns")?;
    }
    if fields.next().is_some() {
        return Err("Extra tab in GFF3 record".into());
    }
    if cols[2] != opt.feature {
        return Ok(None);
    }
    let pos = |s: &str| {
        s.parse::<i32>()
            .ok()
            .filter(|&v| v > 0)
            .ok_or("Expected positive 32-bit GFF3 coordinates")
    };
    let (start, end) = (pos(cols[3])?, pos(cols[4])?);
    if end < start {
        return Err("GFF3 end precedes start".into());
    }
    let chrom = decode(cols[0])?;
    let id = identifier(cols[8], opt)?;
    Ok(Some(Position {
        chrom,
        id,
        start,
        end,
    }))
}

fn bed(line: &str) -> Result<Position, String> {
    let mut fields = line.split('\t');
    let chrom = fields.next().unwrap_or_default();
    let mut coord = || {
        fields
            .next()
            .and_then(|v| v.parse::<i32>().ok())
            .filter(|&v| v >= 0)
            .ok_or("Expected nonnegative 32-bit BED coordinates")
    };
    let (left, end) = (coord()?, coord()?);
    if end <= left {
        return Err("Expected a nonempty BED interval with end > start".into());
    }
    let id = fields.next().ok_or("BED needs a unique name in column 4")?;
    valid_field(id)?;
    if id.contains(',') {
        return Err("A comma in a gene ID is ambiguous in .tandem output".into());
    }
    // BED is zero-based, half-open. MCScanX receives one-based inclusive positions.
    Ok(Position {
        chrom: chrom.into(),
        id: id.into(),
        start: left + 1,
        end,
    })
}

/// Parse a single file incrementally. The caller owns the identifier index.
pub fn read_positions(
    path: &str,
    format: Format,
    selection: &Selection,
    mut emit: impl FnMut(Position) -> Result<(), String>,
) -> Result<usize, String> {
    selection.validate()?;
    let mut input = reader(path)?;
    let mut line = String::new();
    let mut count = 0;
    let mut row = 0;
    loop {
        line.clear();
        if input
            .read_line(&mut line)
            .map_err(|e| format!("{path}: {e}"))?
            == 0
        {
            break;
        }
        row += 1;
        let record = line.trim_end_matches(['\r', '\n']);
        if format == Format::Gff3 && record.trim_end() == "##FASTA" {
            // Validate the trailer of compressed input even when a FASTA section follows.
            if path.ends_with(".gz") {
                std::io::copy(&mut input, &mut std::io::sink())
                    .map_err(|e| format!("{path}: {e}"))?;
            }
            break;
        }
        if record.is_empty() || record.starts_with('#') {
            continue;
        }
        let context = |e: String| format!("{path}:{row}: {e}");
        let position = match format {
            Format::Gff3 => match gff3(record, selection).map_err(context)? {
                Some(p) => p,
                None => continue,
            },
            Format::Bed => {
                if record.starts_with("track ") || record.starts_with("browser ") {
                    continue;
                }
                bed(record).map_err(context)?
            }
            Format::Classic => return Err("Expected GFF3 or BED".into()),
        };
        valid_field(&position.chrom).map_err(context)?;
        if position.chrom.contains(['/', '\\']) || cfg!(windows) && position.chrom.contains(':') {
            return Err(context(format!(
                "Unsafe chromosome name for HTML output {:?}",
                position.chrom
            )));
        }
        emit(position).map_err(context)?;
        count += 1;
    }
    if count == 0 {
        return Err(match format {
            Format::Bed => format!("{path}: no BED records"),
            _ => format!("{path}: no {} records. Check --feature", selection.feature),
        });
    }
    Ok(count)
}
