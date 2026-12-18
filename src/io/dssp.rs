//! PDBe secondary-structure labels for backbone benchmarking.
//!
//! Labels come from the PDBe `pdb/entry/secondary_structure` record
//! (DSSP-derived helix/strand ranges with author residue numbering), never
//! from SHT geometry. The parser is a minimal purpose-built JSON reader so
//! the crate stays dependency-free; it supports exactly the shapes this
//! module queries and fails closed on anything else.

/// One author-numbered secondary-structure range on one chain.
#[derive(Clone, Debug, PartialEq)]
pub struct SsRange {
    /// PDBe `chain_id` for the range.
    pub chain_id: String,
    /// PDBe `struct_asym_id` for the range.
    pub struct_asym_id: String,
    /// Inclusive author residue number at the range start.
    pub start: i64,
    /// Author insertion code at the range start, if any.
    pub start_insertion: Option<String>,
    /// Inclusive author residue number at the range end.
    pub end: i64,
    /// Author insertion code at the range end, if any.
    pub end_insertion: Option<String>,
    /// `Helix` for `helices` ranges, `Strand` for `strands` ranges.
    pub class: SsClass,
}

/// Label classes exposed by the PDBe record.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum SsClass {
    Helix,
    Strand,
}

#[derive(Clone, Debug)]
enum Value {
    Null,
    Bool,
    Number(f64),
    Str(String),
    Array(Vec<Value>),
    Object(Vec<(String, Value)>),
}

impl Value {
    fn get(&self, key: &str) -> Option<&Value> {
        match self {
            Value::Object(fields) => fields.iter().find(|(name, _)| name == key).map(|(_, v)| v),
            _ => None,
        }
    }

    fn as_str(&self) -> Option<&str> {
        match self {
            Value::Str(text) => Some(text),
            _ => None,
        }
    }

    fn as_i64(&self) -> Option<i64> {
        match self {
            Value::Number(value) if value.is_finite() && value.fract() == 0.0 => {
                Some(*value as i64)
            }
            _ => None,
        }
    }

    fn as_array(&self) -> Option<&[Value]> {
        match self {
            Value::Array(items) => Some(items),
            _ => None,
        }
    }
}

struct Parser<'a> {
    bytes: &'a [u8],
    cursor: usize,
}

fn parse_error(message: &str, cursor: usize) -> String {
    format!("PDBe label JSON error at byte {cursor}: {message}")
}

impl<'a> Parser<'a> {
    fn peek(&self) -> Option<u8> {
        self.bytes.get(self.cursor).copied()
    }

    fn skip_space(&mut self) {
        while matches!(self.peek(), Some(b' ' | b'\n' | b'\r' | b'\t')) {
            self.cursor += 1;
        }
    }

    fn literal(&mut self, word: &str) -> Result<(), String> {
        if self.bytes[self.cursor..].starts_with(word.as_bytes()) {
            self.cursor += word.len();
            Ok(())
        } else {
            Err(parse_error("bad literal", self.cursor))
        }
    }

    fn string(&mut self) -> Result<String, String> {
        if self.peek() != Some(b'"') {
            return Err(parse_error("expected string", self.cursor));
        }
        self.cursor += 1;
        let mut out = String::new();
        loop {
            match self.peek() {
                None => return Err(parse_error("unterminated string", self.cursor)),
                Some(b'"') => {
                    self.cursor += 1;
                    return Ok(out);
                }
                Some(b'\\') => {
                    self.cursor += 1;
                    match self.peek() {
                        Some(b'"') => out.push('"'),
                        Some(b'\\') => out.push('\\'),
                        Some(b'/') => out.push('/'),
                        Some(b'n') => out.push('\n'),
                        Some(b't') => out.push('\t'),
                        Some(b'u') => {
                            if self.cursor + 5 > self.bytes.len() {
                                return Err(parse_error("bad unicode escape", self.cursor));
                            }
                            let hex =
                                std::str::from_utf8(&self.bytes[self.cursor + 1..self.cursor + 5])
                                    .map_err(|_| parse_error("bad unicode escape", self.cursor))?;
                            let code = u32::from_str_radix(hex, 16)
                                .map_err(|_| parse_error("bad unicode escape", self.cursor))?;
                            out.push(
                                char::from_u32(code)
                                    .ok_or_else(|| parse_error("bad code point", self.cursor))?,
                            );
                            self.cursor += 5;
                            continue;
                        }
                        _ => return Err(parse_error("bad escape", self.cursor)),
                    }
                    self.cursor += 1;
                }
                Some(byte) => {
                    out.push(byte as char);
                    self.cursor += 1;
                }
            }
        }
    }

    fn number(&mut self) -> Result<f64, String> {
        let start = self.cursor;
        if self.peek() == Some(b'-') {
            self.cursor += 1;
        }
        while matches!(
            self.peek(),
            Some(b'0'..=b'9' | b'.' | b'e' | b'E' | b'+' | b'-')
        ) {
            self.cursor += 1;
        }
        let text = std::str::from_utf8(&self.bytes[start..self.cursor])
            .map_err(|_| parse_error("bad number", start))?;
        text.parse::<f64>()
            .map_err(|_| parse_error("bad number", start))
    }

    fn value(&mut self) -> Result<Value, String> {
        self.skip_space();
        match self.peek() {
            Some(b'{') => self.object(),
            Some(b'[') => self.array(),
            Some(b'"') => Ok(Value::Str(self.string()?)),
            Some(b't') => {
                self.literal("true")?;
                Ok(Value::Bool)
            }
            Some(b'f') => {
                self.literal("false")?;
                Ok(Value::Bool)
            }
            Some(b'n') => {
                self.literal("null")?;
                Ok(Value::Null)
            }
            Some(b'-') | Some(b'0'..=b'9') => Ok(Value::Number(self.number()?)),
            _ => Err(parse_error("unexpected value", self.cursor)),
        }
    }

    fn object(&mut self) -> Result<Value, String> {
        self.cursor += 1;
        let mut fields = Vec::new();
        loop {
            self.skip_space();
            match self.peek() {
                Some(b'}') => {
                    self.cursor += 1;
                    return Ok(Value::Object(fields));
                }
                None => return Err(parse_error("unterminated object", self.cursor)),
                _ => {}
            }
            let key = self.string()?;
            self.skip_space();
            if self.peek() != Some(b':') {
                return Err(parse_error("expected colon", self.cursor));
            }
            self.cursor += 1;
            let value = self.value()?;
            fields.push((key, value));
            self.skip_space();
            match self.peek() {
                Some(b',') => {
                    self.cursor += 1;
                }
                Some(b'}') => {}
                _ => return Err(parse_error("expected comma or brace", self.cursor)),
            }
        }
    }

    fn array(&mut self) -> Result<Value, String> {
        self.cursor += 1;
        let mut items = Vec::new();
        loop {
            self.skip_space();
            match self.peek() {
                Some(b']') => {
                    self.cursor += 1;
                    return Ok(Value::Array(items));
                }
                None => return Err(parse_error("unterminated array", self.cursor)),
                _ => {}
            }
            items.push(self.value()?);
            self.skip_space();
            match self.peek() {
                Some(b',') => {
                    self.cursor += 1;
                }
                Some(b']') => {}
                _ => return Err(parse_error("expected comma or bracket", self.cursor)),
            }
        }
    }
}

fn parse_json(contents: &str) -> Result<Value, String> {
    let mut parser = Parser {
        bytes: contents.as_bytes(),
        cursor: 0,
    };
    let value = parser.value()?;
    parser.skip_space();
    if parser.cursor != parser.bytes.len() {
        return Err(parse_error("trailing bytes", parser.cursor));
    }
    Ok(value)
}

fn endpoint(point: &Value) -> Result<(i64, Option<String>), String> {
    let number = point
        .get("author_residue_number")
        .and_then(Value::as_i64)
        .ok_or_else(|| "label endpoint needs author_residue_number".to_owned())?;
    let insertion = point
        .get("author_insertion_code")
        .and_then(|value| match value {
            Value::Null => None,
            Value::Str(text) if text == "." || text == "?" || text.is_empty() => None,
            Value::Str(text) => Some(text.clone()),
            _ => None,
        });
    Ok((number, insertion))
}

/// Read helix/strand author-numbered ranges from a PDBe
/// `pdb/entry/secondary_structure` document.
///
/// The single top-level key is the lower-case entry ID; every molecule,
/// chain, and range beneath it is visited. Unknown extra fields are
/// ignored, but a missing `helices`/`strands` shape or a malformed range
/// fails closed.
pub fn read_pdbe_labels(contents: &str) -> Result<Vec<SsRange>, String> {
    let root = parse_json(contents)?;
    let Value::Object(entries) = &root else {
        return Err("label document must be a top-level object".into());
    };
    if entries.len() != 1 {
        return Err("label document must hold exactly one entry".into());
    }
    let mut ranges = Vec::new();
    let molecules = entries[0]
        .1
        .get("molecules")
        .and_then(Value::as_array)
        .ok_or("label document needs molecules")?;
    for molecule in molecules {
        let chains = molecule
            .get("chains")
            .and_then(Value::as_array)
            .ok_or("label molecule needs chains")?;
        for chain in chains {
            let chain_id = chain
                .get("chain_id")
                .and_then(Value::as_str)
                .ok_or("label chain needs chain_id")?
                .to_owned();
            let struct_asym_id = chain
                .get("struct_asym_id")
                .and_then(Value::as_str)
                .ok_or("label chain needs struct_asym_id")?
                .to_owned();
            let structure = chain
                .get("secondary_structure")
                .ok_or("label chain needs secondary_structure")?;
            for (key, class) in [("helices", SsClass::Helix), ("strands", SsClass::Strand)] {
                // An absent class key means no ranges of that class; a present
                // but malformed one still fails closed.
                let items: &[Value] = match structure.get(key) {
                    None => &[],
                    Some(value) => value.as_array().ok_or_else(|| {
                        format!("label chain {key} must be an array when present")
                    })?,
                };
                for item in items {
                    let (start, start_insertion) = endpoint(
                        item.get("start")
                            .ok_or_else(|| format!("label {key} range needs start"))?,
                    )?;
                    let (end, end_insertion) = endpoint(
                        item.get("end")
                            .ok_or_else(|| format!("label {key} range needs end"))?,
                    )?;
                    if end < start {
                        return Err(format!("label {key} range end precedes start"));
                    }
                    ranges.push(SsRange {
                        chain_id: chain_id.clone(),
                        struct_asym_id: struct_asym_id.clone(),
                        start,
                        start_insertion,
                        end,
                        end_insertion,
                        class,
                    });
                }
            }
        }
    }
    Ok(ranges)
}

#[cfg(test)]
mod tests {
    use super::*;

    const MINI: &str = r#"{"1abc":{"molecules":[{"chains":[{"chain_id":"A","struct_asym_id":"A","secondary_structure":{"helices":[{"start":{"residue_number":3,"author_residue_number":2,"author_insertion_code":null},"end":{"residue_number":31,"author_residue_number":30,"author_insertion_code":null}}],"strands":[]}}]}]}}"#;

    #[test]
    fn helix_range_parses_with_author_numbers() {
        let ranges = read_pdbe_labels(MINI).unwrap();
        assert_eq!(ranges.len(), 1);
        assert_eq!(ranges[0].class, SsClass::Helix);
        assert_eq!(ranges[0].start, 2);
        assert_eq!(ranges[0].end, 30);
        assert_eq!(ranges[0].chain_id, "A");
    }

    #[test]
    fn malformed_documents_fail_closed() {
        assert!(read_pdbe_labels("not json").is_err());
        assert!(read_pdbe_labels(r#"{"a":{},"b":{}}"#).is_err());
        assert!(read_pdbe_labels(r#"{"a":{"molecules":[]}}"#).is_ok());
        assert!(read_pdbe_labels(r#"{"a":{"molecules":[{"chains":[]}]}}"#).is_ok());
    }

    #[test]
    fn reversed_ranges_fail_closed() {
        let bad = MINI.replace(
            r#""author_residue_number":30"#,
            r#""author_residue_number":1"#,
        );
        assert!(read_pdbe_labels(&bad).is_err());
    }
}
