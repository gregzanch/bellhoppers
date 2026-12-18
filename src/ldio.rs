//! A reader that follows the rules of Fortran list-directed input (`READ( unit, * ) ...`),
//! which is how every BELLHOP input file is defined.
//!
//! The rules that matter for environment files:
//!  * every `READ` statement starts on a fresh line and discards whatever is left of the
//!    last line it touched (which is why trailing `! comments` are harmless);
//!  * values are separated by blanks, commas or line ends; a `READ` continues onto the
//!    following lines until it has filled all of its items;
//!  * a slash `/` ends the `READ` early and leaves the remaining items unchanged;
//!  * character values may be quoted with `'` or `"`; `r*c` repeats a constant `r` times.

use crate::error::{BhError, Result};
use std::path::Path;

#[derive(Debug, Clone)]
pub struct LdReader {
    name: String,
    lines: Vec<String>,
    pos: usize,
}

impl LdReader {
    pub fn from_file(path: &Path) -> Result<Self> {
        let bytes = std::fs::read(path)
            .map_err(|e| BhError::Io(format!("unable to open {}: {e}", path.display())))?;
        let text = String::from_utf8_lossy(&bytes).into_owned();
        Ok(Self::from_text(&path.display().to_string(), &text))
    }

    pub fn from_text(name: &str, text: &str) -> Self {
        LdReader {
            name: name.to_string(),
            lines: text.lines().map(|l| l.trim_end_matches('\r').to_string()).collect(),
            pos: 0,
        }
    }

    /// Begin a new `READ` statement.
    pub fn record(&mut self) -> LdRecord<'_> {
        let line = self.pos;
        LdRecord { rd: self, line, col: 0, done: false, touched: false, repeat: 0, repeat_val: None }
    }

    pub fn name(&self) -> &str {
        &self.name
    }

    /// Line number (1-based) of the next record, for messages.
    pub fn line_number(&self) -> usize {
        self.pos + 1
    }
}

enum Tok {
    Value(String),
    Null,
    End,
}

pub struct LdRecord<'a> {
    rd: &'a mut LdReader,
    line: usize,
    col: usize,
    done: bool,
    touched: bool,
    repeat: usize,
    repeat_val: Option<String>,
}

impl Drop for LdRecord<'_> {
    fn drop(&mut self) {
        // the next READ starts on the line after the last one this READ touched
        self.rd.pos = if self.touched { self.line + 1 } else { self.line + 1 }.min(self.rd.lines.len().max(self.line + 1));
    }
}

impl LdRecord<'_> {
    fn err(&self, message: impl Into<String>) -> BhError {
        BhError::Input { file: self.rd.name.clone(), line: self.line + 1, message: message.into() }
    }

    fn next_token(&mut self) -> Result<Tok> {
        if self.done {
            return Ok(Tok::End);
        }
        if self.repeat > 0 {
            self.repeat -= 1;
            return Ok(match &self.repeat_val {
                Some(v) => Tok::Value(v.clone()),
                None => Tok::Null,
            });
        }
        loop {
            if self.line >= self.rd.lines.len() {
                return Err(self.err("end of file while reading"));
            }
            let bytes = self.rd.lines[self.line].as_bytes();
            // skip blanks
            while self.col < bytes.len() && (bytes[self.col] == b' ' || bytes[self.col] == b'\t') {
                self.col += 1;
            }
            if self.col >= bytes.len() {
                // continue on the next line
                self.line += 1;
                self.col = 0;
                continue;
            }
            self.touched = true;
            let ch = bytes[self.col];
            if ch == b'/' {
                self.done = true;
                return Ok(Tok::End);
            }
            if ch == b',' {
                self.col += 1;
                return Ok(Tok::Null);
            }
            let (val, quoted) = if ch == b'\'' || ch == b'"' {
                let q = ch;
                let mut out = Vec::new();
                self.col += 1;
                loop {
                    if self.col >= bytes.len() {
                        break; // unterminated: take the rest of the line
                    }
                    let c = bytes[self.col];
                    if c == q {
                        if self.col + 1 < bytes.len() && bytes[self.col + 1] == q {
                            out.push(q);
                            self.col += 2;
                            continue;
                        }
                        self.col += 1;
                        break;
                    }
                    out.push(c);
                    self.col += 1;
                }
                (String::from_utf8_lossy(&out).into_owned(), true)
            } else {
                let start = self.col;
                while self.col < bytes.len() {
                    let c = bytes[self.col];
                    if c == b' ' || c == b'\t' || c == b',' || c == b'/' {
                        break;
                    }
                    self.col += 1;
                }
                (String::from_utf8_lossy(&bytes[start..self.col]).into_owned(), false)
            };
            // consume the separator that follows the value: blanks and at most one comma
            let bytes = self.rd.lines[self.line].as_bytes();
            let mut c2 = self.col;
            while c2 < bytes.len() && (bytes[c2] == b' ' || bytes[c2] == b'\t') {
                c2 += 1;
            }
            if c2 < bytes.len() && bytes[c2] == b',' {
                self.col = c2 + 1;
            }
            // repeat count  r*c
            if !quoted {
                if let Some(star) = val.find('*') {
                    if star > 0 && val[..star].bytes().all(|b| b.is_ascii_digit()) {
                        let r: usize = val[..star].parse().unwrap_or(1);
                        let rest = &val[star + 1..];
                        let item = if rest.is_empty() { None } else { Some(rest.to_string()) };
                        if r == 0 {
                            continue;
                        }
                        self.repeat = r - 1;
                        self.repeat_val = item.clone();
                        return Ok(match item {
                            Some(v) => Tok::Value(v),
                            None => Tok::Null,
                        });
                    }
                }
            }
            return Ok(Tok::Value(val));
        }
    }

    fn parse_real(&self, s: &str) -> Result<f64> {
        let t = s.trim();
        let mut norm = String::with_capacity(t.len());
        let mut prev: Option<char> = None;
        for c in t.chars() {
            match c {
                'd' | 'D' | 'e' | 'E' | 'q' | 'Q' => norm.push('e'),
                '+' | '-' => {
                    // Fortran allows an exponent without a letter: 1.5+3
                    if let Some(p) = prev {
                        if p.is_ascii_digit() || p == '.' {
                            norm.push('e');
                        }
                    }
                    norm.push(c);
                }
                _ => norm.push(c),
            }
            prev = Some(c);
        }
        norm.parse::<f64>().map_err(|_| self.err(format!("bad real number '{s}'")))
    }

    /// Read a double; returns `false` (leaving `v` untouched) for a null value or after a `/`.
    pub fn f64(&mut self, v: &mut f64) -> Result<bool> {
        match self.next_token()? {
            Tok::Value(s) => {
                *v = self.parse_real(&s)?;
                Ok(true)
            }
            _ => Ok(false),
        }
    }

    pub fn f32(&mut self, v: &mut f32) -> Result<bool> {
        match self.next_token()? {
            Tok::Value(s) => {
                // a single precision READ rounds the decimal string straight to single precision
                let t = s.trim().replace(['d', 'D'], "e");
                *v = match t.parse::<f32>() {
                    Ok(x) => x,
                    Err(_) => self.parse_real(&s)? as f32,
                };
                Ok(true)
            }
            _ => Ok(false),
        }
    }

    pub fn i64(&mut self, v: &mut i64) -> Result<bool> {
        match self.next_token()? {
            Tok::Value(s) => {
                let t = s.trim();
                *v = match t.parse::<i64>() {
                    Ok(x) => x,
                    Err(_) => {
                        let x = self.parse_real(t)?;
                        if x.fract() != 0.0 {
                            return Err(self.err(format!("bad integer '{s}'")));
                        }
                        x as i64
                    }
                };
                Ok(true)
            }
            _ => Ok(false),
        }
    }

    pub fn usize(&mut self, v: &mut usize) -> Result<bool> {
        let mut t = *v as i64;
        let got = self.i64(&mut t)?;
        if got {
            if t < 0 {
                return Err(self.err("negative count"));
            }
            *v = t as usize;
        }
        Ok(got)
    }

    pub fn string(&mut self, v: &mut String) -> Result<bool> {
        match self.next_token()? {
            Tok::Value(s) => {
                *v = s;
                Ok(true)
            }
            _ => Ok(false),
        }
    }

    /// Read a character variable of fixed length `N`, blank padded (as Fortran would).
    pub fn chars<const N: usize>(&mut self, v: &mut [u8; N]) -> Result<bool> {
        let mut s = String::new();
        if self.string(&mut s)? {
            let b = s.as_bytes();
            for (i, slot) in v.iter_mut().enumerate() {
                *slot = if i < b.len() { b[i] } else { b' ' };
            }
            Ok(true)
        } else {
            Ok(false)
        }
    }

    /// Read `v.len()` doubles; stops early (leaving the rest untouched) at a `/`.
    pub fn f64_slice(&mut self, v: &mut [f64]) -> Result<()> {
        for x in v.iter_mut() {
            self.f64(x)?;
        }
        Ok(())
    }

    pub fn f32_slice(&mut self, v: &mut [f32]) -> Result<()> {
        for x in v.iter_mut() {
            self.f32(x)?;
        }
        Ok(())
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn list_directed_basics() {
        let mut rd = LdReader::from_text(
            "t",
            "'Munk profile'  ! title\n50.0, 1 /\n  0.0 1548.52 /\n 3*1.5 2*, 7\n1.5d3 'a''b' /\n51\n-20.0 20.0 /\n",
        );
        let mut s = String::new();
        rd.record().string(&mut s).unwrap();
        assert_eq!(s, "Munk profile");
        let (mut f, mut n, mut x) = (0.0, 0usize, 9.0);
        {
            let mut r = rd.record();
            r.f64(&mut f).unwrap();
            r.usize(&mut n).unwrap();
            assert!(!r.f64(&mut x).unwrap());
        }
        assert_eq!((f, n, x), (50.0, 1, 9.0));
        let mut v = [1.0, 2.0, 3.0];
        rd.record().f64_slice(&mut v).unwrap();
        assert_eq!(v, [0.0, 1548.52, 3.0]);
        let mut w = [0.0; 6];
        rd.record().f64_slice(&mut w).unwrap();
        assert_eq!(w, [1.5, 1.5, 1.5, 0.0, 0.0, 7.0]);
        {
            let mut r = rd.record();
            r.f64(&mut f).unwrap();
            r.string(&mut s).unwrap();
        }
        assert_eq!((f, s.as_str()), (1500.0, "a'b"));
        rd.record().usize(&mut n).unwrap();
        assert_eq!(n, 51);
        let mut a = [0.0, 0.0, -999.9];
        rd.record().f64_slice(&mut a).unwrap();
        assert_eq!(a, [-20.0, 20.0, -999.9]);
    }
}
