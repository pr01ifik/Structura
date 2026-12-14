//! Hand-written lexer and recursive-descent parser for Structura-Pipe.
//!
//! ```text
//! line     := '' | '#' comment | env | assign | expr | '\ce{' ... '}'
//! env      := 'env' (ident '=' value)*          value := number | string | ident | list
//! assign   := ident '=' expr
//! expr     := pipe ['as' string]
//! pipe     := primary ('|' call)*                (a | f(x) == f(a, x))
//! primary  := number | string | ident | call | list | '(' expr ')'
//! call     := ident '(' [arg (',' arg)* [',']] ')'      arg := [ident '='] expr
//! list     := '[' [expr (',' expr)*] ']'
//! ```

use super::ast::*;

#[derive(Debug, Clone, PartialEq)]
enum Tok {
    Ident(String),
    Num(f64),
    Str(String),
    Eq,
    Pipe,
    LParen,
    RParen,
    LBrack,
    RBrack,
    Comma,
}

impl Tok {
    fn describe(&self) -> String {
        match self {
            Tok::Ident(s) => tr!("identifier \"{s}\"", "l'identifiant « {s} »", "el identificador \"{s}\""),
            Tok::Num(n) => tr!("number {n}", "le nombre {n}", "el número {n}"),
            Tok::Str(s) => tr!("string \"{s}\"", "la chaîne \"{s}\"", "la cadena \"{s}\""),
            Tok::Eq => "\"=\"".into(),
            Tok::Pipe => "\"|\"".into(),
            Tok::LParen => "\"(\"".into(),
            Tok::RParen => "\")\"".into(),
            Tok::LBrack => "\"[\"".into(),
            Tok::RBrack => "\"]\"".into(),
            Tok::Comma => "\",\"".into(),
        }
    }
}

/// Tokens with their 1-based column.
fn lex(line: &str) -> Result<Vec<(Tok, usize)>, String> {
    let c: Vec<char> = line.chars().collect();
    let mut i = 0;
    let mut out = vec![];
    while i < c.len() {
        let ch = c[i];
        let col = i + 1;
        match ch {
            ' ' | '\t' | '\r' => i += 1,
            '#' => break,
            '=' => {
                out.push((Tok::Eq, col));
                i += 1
            }
            '|' => {
                out.push((Tok::Pipe, col));
                i += 1
            }
            '(' => {
                out.push((Tok::LParen, col));
                i += 1
            }
            ')' => {
                out.push((Tok::RParen, col));
                i += 1
            }
            '[' => {
                out.push((Tok::LBrack, col));
                i += 1
            }
            ']' => {
                out.push((Tok::RBrack, col));
                i += 1
            }
            ',' => {
                out.push((Tok::Comma, col));
                i += 1
            }
            '"' if c.get(i + 1) == Some(&'"') && c.get(i + 2) == Some(&'"') => {
                // raw triple-quoted string, may span lines
                i += 3;
                let st = i;
                loop {
                    if i + 2 >= c.len() + 0 && !(i + 2 < c.len() + 1 && c.get(i..i + 3) == Some(&['"', '"', '"'][..])) {
                        return Err(tr!("column {col}: unterminated string", "colonne {col} : chaîne non terminée", "columna {col}: cadena sin terminar"));
                    }
                    if c.get(i..i + 3) == Some(&['"', '"', '"'][..]) {
                        break;
                    }
                    i += 1;
                }
                let txt: String = c[st..i].iter().collect();
                i += 3;
                out.push((Tok::Str(txt.strip_prefix('\n').unwrap_or(&txt).to_string()), col));
            }
            '"' | '\'' => {
                let q = ch;
                i += 1;
                let mut s = String::new();
                loop {
                    let Some(&d) = c.get(i) else {
                        return Err(tr!("column {col}: unterminated string", "colonne {col} : chaîne non terminée", "columna {col}: cadena sin terminar"));
                    };
                    i += 1;
                    if d == q {
                        break;
                    }
                    if d == '\\' {
                        match c.get(i) {
                            Some('n') => s.push('\n'),
                            Some('t') => s.push('\t'),
                            Some(&e) => s.push(e),
                            None => return Err(tr!("column {col}: unterminated string", "colonne {col} : chaîne non terminée", "columna {col}: cadena sin terminar")),
                        }
                        i += 1;
                    } else {
                        s.push(d);
                    }
                }
                out.push((Tok::Str(s), col));
            }
            d if d.is_ascii_digit()
                || ((d == '-' || d == '+' || d == '.')
                    && c.get(i + 1).is_some_and(|x| x.is_ascii_digit() || *x == '.')) =>
            {
                let st = i;
                i += 1;
                while i < c.len() && (c[i].is_ascii_digit() || c[i] == '.') {
                    i += 1;
                }
                if i < c.len() && (c[i] == 'e' || c[i] == 'E') {
                    let mut j = i + 1;
                    if j < c.len() && (c[j] == '+' || c[j] == '-') {
                        j += 1;
                    }
                    if j < c.len() && c[j].is_ascii_digit() {
                        while j < c.len() && c[j].is_ascii_digit() {
                            j += 1;
                        }
                        i = j;
                    }
                }
                let txt: String = c[st..i].iter().collect();
                let n: f64 = txt
                    .parse()
                    .map_err(|_| tr!("column {col}: invalid number \"{txt}\"", "colonne {col} : nombre invalide « {txt} »", "columna {col}: número no válido \"{txt}\""))?;
                out.push((Tok::Num(n), col));
            }
            d if d.is_alphabetic() || d == '_' => {
                let st = i;
                while i < c.len() && (c[i].is_alphanumeric() || c[i] == '_') {
                    i += 1;
                }
                out.push((Tok::Ident(c[st..i].iter().collect()), col));
            }
            other => return Err(tr!("column {col}: unexpected character \"{other}\"", "colonne {col} : caractère inattendu « {other} »", "columna {col}: carácter inesperado \"{other}\"")),
        }
    }
    Ok(out)
}

struct Parser {
    toks: Vec<(Tok, usize)>,
    pos: usize,
}

impl Parser {
    fn peek(&self) -> Option<&Tok> {
        self.toks.get(self.pos).map(|t| &t.0)
    }
    fn peek_at(&self, k: usize) -> Option<&Tok> {
        self.toks.get(self.pos + k).map(|t| &t.0)
    }
    fn col(&self) -> usize {
        self.toks.get(self.pos).map(|t| t.1).unwrap_or_else(|| {
            self.toks.last().map(|t| t.1 + 1).unwrap_or(1)
        })
    }
    fn next(&mut self) -> Option<Tok> {
        let t = self.toks.get(self.pos).map(|t| t.0.clone());
        self.pos += 1;
        t
    }
    fn err<T>(&self, msg: impl Into<String>) -> Result<T, String> {
        let msg: String = msg.into();
        Err(tr!("column {}: {}", "colonne {} : {}", "columna {}: {}", self.col(), msg))
    }
    fn expect(&mut self, t: Tok, what: &str) -> Result<(), String> {
        if self.peek() == Some(&t) {
            self.pos += 1;
            Ok(())
        } else {
            match self.peek() {
                Some(x) => self.err(tr!("\"{}\" expected, found {}", "« {} » attendu, trouvé {}", "se esperaba \"{}\", se encontró {}", what, x.describe())),
                None => self.err(tr!("\"{what}\" expected at end of line", "« {what} » attendu en fin de ligne", "se esperaba \"{what}\" al final de la línea")),
            }
        }
    }

    fn expr(&mut self) -> Result<Expr, String> {
        let mut e = self.primary()?;
        while self.peek() == Some(&Tok::Pipe) {
            self.pos += 1;
            let name = match self.next() {
                Some(Tok::Ident(n)) => n,
                Some(t) => {
                    self.pos -= 1;
                    return self.err(tr!("function expected after \"|\", found {}", "fonction attendue après « | », trouvé {}", "se esperaba una función tras \"|\", se encontró {}", t.describe()));
                }
                None => return self.err(tr!("function expected after \"|\"", "fonction attendue après « | »", "se esperaba una función tras \"|\"")),
            };
            let mut args = if self.peek() == Some(&Tok::LParen) {
                self.args()?
            } else {
                vec![]
            };
            args.insert(0, Arg { name: None, value: e });
            e = Expr::Call(Call { name, args });
        }
        if matches!(self.peek(), Some(Tok::Ident(s)) if s == "as") {
            self.pos += 1;
            match self.next() {
                Some(Tok::Str(s)) => e = Expr::As(Box::new(e), s),
                _ => {
                    self.pos -= 1;
                    return self.err(tr!("quoted name expected after \"as\"", "nom entre guillemets attendu après « as »", "se esperaba un nombre entre comillas tras \"as\""));
                }
            }
        }
        Ok(e)
    }

    fn args(&mut self) -> Result<Vec<Arg>, String> {
        self.expect(Tok::LParen, "(")?;
        let mut args = vec![];
        loop {
            if self.peek() == Some(&Tok::RParen) {
                self.pos += 1;
                break;
            }
            let name = match (self.peek(), self.peek_at(1)) {
                (Some(Tok::Ident(n)), Some(Tok::Eq)) => {
                    let n = n.clone();
                    self.pos += 2;
                    Some(n)
                }
                _ => None,
            };
            let value = self.expr()?;
            args.push(Arg { name, value });
            match self.peek() {
                Some(Tok::Comma) => self.pos += 1,
                Some(Tok::RParen) => {}
                Some(t) => return self.err(tr!("\",\" or \")\" expected, found {}", "« , » ou « ) » attendu, trouvé {}", "se esperaba \",\" o \")\", se encontró {}", t.describe())),
                None => return self.err(tr!("missing closing parenthesis \")\"", "parenthèse « ) » manquante", "falta el paréntesis \")\"")),
            }
        }
        Ok(args)
    }

    fn primary(&mut self) -> Result<Expr, String> {
        match self.peek().cloned() {
            Some(Tok::Num(n)) => {
                self.pos += 1;
                Ok(Expr::Num(n))
            }
            Some(Tok::Str(s)) => {
                self.pos += 1;
                Ok(Expr::Str(s))
            }
            Some(Tok::Ident(name)) => {
                self.pos += 1;
                if self.peek() == Some(&Tok::LParen) {
                    let args = self.args()?;
                    Ok(Expr::Call(Call { name, args }))
                } else {
                    Ok(Expr::Ident(name))
                }
            }
            Some(Tok::LBrack) => {
                self.pos += 1;
                let mut items = vec![];
                loop {
                    if self.peek() == Some(&Tok::RBrack) {
                        self.pos += 1;
                        break;
                    }
                    items.push(self.expr()?);
                    match self.peek() {
                        Some(Tok::Comma) => self.pos += 1,
                        Some(Tok::RBrack) => {}
                        Some(t) => {
                            return self.err(tr!("\",\" or \"]\" expected, found {}", "« , » ou « ] » attendu, trouvé {}", "se esperaba \",\" o \"]\", se encontró {}", t.describe()))
                        }
                        None => return self.err(tr!("missing closing bracket \"]\"", "crochet « ] » manquant", "falta el corchete \"]\"")),
                    }
                }
                Ok(Expr::List(items))
            }
            Some(Tok::LParen) => {
                self.pos += 1;
                let e = self.expr()?;
                self.expect(Tok::RParen, ")")?;
                Ok(e)
            }
            Some(t) => self.err(tr!("expression expected, found {}", "expression attendue, trouvé {}", "se esperaba una expresión, se encontró {}", t.describe())),
            None => self.err(tr!("expression expected at end of line", "expression attendue en fin de ligne", "se esperaba una expresión al final de la línea")),
        }
    }

    fn env_value(&mut self) -> Result<Expr, String> {
        self.expr()
    }
}

/// Parse one source line. `Ok(None)` for blank lines and comments.
pub fn parse_line(line_no: usize, text: &str) -> Result<Option<Stmt>, super::ScriptError> {
    let mk = |msg: String| super::ScriptError { line: line_no, msg };
    let t = text.trim();
    if t.is_empty() || t.starts_with('#') {
        return Ok(None);
    }
    if t.starts_with("\\ce") {
        // strip a trailing comment (a '#' outside the braces)
        let mut depth = 0i32;
        let mut end = t.len();
        for (i, ch) in t.char_indices() {
            match ch {
                '{' => depth += 1,
                '}' => depth -= 1,
                '#' if depth <= 0 => {
                    end = i;
                    break;
                }
                _ => {}
            }
        }
        return Ok(Some(Stmt {
            line: line_no,
            kind: StmtKind::Equation(t[..end].trim().to_string()),
        }));
    }
    let toks = lex(t).map_err(mk)?;
    if toks.is_empty() {
        return Ok(None);
    }
    let mut p = Parser { toks, pos: 0 };
    let kind = match (p.peek().cloned(), p.peek_at(1).cloned(), p.peek_at(2).cloned()) {
        (Some(Tok::Ident(k)), None, _) if k == "env" => {
            p.pos = 1;
            StmtKind::Env(vec![])
        }
        (Some(Tok::Ident(k)), Some(Tok::Ident(_)), Some(Tok::Eq)) if k == "env" => {
            p.pos = 1;
            let mut kv = vec![];
            while p.peek().is_some() {
                let key = match p.next() {
                    Some(Tok::Ident(k)) => k,
                    Some(t) => {
                        p.pos -= 1;
                        return Err(mk(p
                            .err::<()>(tr!("parameter name expected, found {}", "nom de paramètre attendu, trouvé {}", "se esperaba un nombre de parámetro, se encontró {}", t.describe()))
                            .unwrap_err()));
                    }
                    None => unreachable!(),
                };
                p.expect(Tok::Eq, "=").map_err(mk)?;
                let v = p.env_value().map_err(mk)?;
                kv.push((key, v));
            }
            StmtKind::Env(kv)
        }
        (Some(Tok::Ident(name)), Some(Tok::Eq), _) => {
            p.pos = 2;
            let e = p.expr().map_err(mk)?;
            StmtKind::Assign(name, e)
        }
        _ => StmtKind::Expr(p.expr().map_err(mk)?),
    };
    if let Some(t) = p.peek() {
        return Err(mk(tr!("column {}: unexpected element, {}", "colonne {} : élément inattendu, {}", "columna {}: elemento inesperado, {}", p.col(), t.describe())));
    }
    Ok(Some(Stmt { line: line_no, kind }))
}

#[cfg(test)]
mod tests {
    use super::*;

    fn p(s: &str) -> Stmt {
        parse_line(1, s).unwrap().unwrap()
    }

    #[test]
    fn pipes_desugar() {
        let s = p("m = brick(\"glucose\") | snap(\"O4\", brick(\"glucose\"), \"C1\")");
        let StmtKind::Assign(n, Expr::Call(c)) = s.kind else { panic!() };
        assert_eq!(n, "m");
        assert_eq!(c.name, "snap");
        assert_eq!(c.args.len(), 4);
        assert!(matches!(&c.args[0].value, Expr::Call(x) if x.name == "brick"));
    }

    #[test]
    fn as_and_comments() {
        let s = p("f = smiles(\"CC#C\") as \"Prop # yne\"  # comment");
        let StmtKind::Assign(_, Expr::As(_, n)) = s.kind else { panic!() };
        assert_eq!(n, "Prop # yne");
        assert!(parse_line(3, "   # only comment").unwrap().is_none());
    }

    #[test]
    fn env_and_kwargs() {
        let s = p("env temp=310.15 ph=7.4 enzymes=[hexokinase, \"pfk\"]");
        let StmtKind::Env(kv) = s.kind else { panic!() };
        assert_eq!(kv.len(), 3);
        let s = p("simulate(glc=1000, t=10)");
        let StmtKind::Expr(Expr::Call(c)) = s.kind else { panic!() };
        assert_eq!(c.args[0].name.as_deref(), Some("glc"));
    }

    #[test]
    fn errors_have_lines() {
        let e = parse_line(7, "x = (1").unwrap_err();
        assert_eq!(e.line, 7);
        let e = parse_line(2, "x = 1 2").unwrap_err();
        assert_eq!(e.line, 2);
        assert!(parse_line(1, "x = @").is_err());
        assert!(parse_line(1, "x = \"abc").is_err());
    }
}
