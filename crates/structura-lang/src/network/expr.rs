//! Math expressions for rate laws: parser, evaluator, Antimony printer.
//!
//! Grammar: `+ - * / ^` (`^` right-associative, binds tighter than unary minus),
//! parentheses, numbers (`1e-3`), identifiers, and the functions `exp ln log log10 sqrt abs
//! pow min max floor ceil sin cos tan`. `log` is the natural logarithm (as in Antimony).

use serde::{Deserialize, Serialize};
use std::collections::{BTreeSet, HashMap};

#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub enum Expr {
    Num(f64),
    Var(String),
    Neg(Box<Expr>),
    /// Binary operation: `+ - * / ^`.
    Bin(char, Box<Expr>, Box<Expr>),
    Call(String, Vec<Expr>),
}

fn canon_fn(n: &str) -> Option<(&'static str, usize)> {
    // (canonical name, arity; 0 = variadic >=1 for min/max)
    Some(match n {
        "exp" => ("exp", 1),
        "ln" | "log" => ("ln", 1),
        "log10" => ("log10", 1),
        "sqrt" => ("sqrt", 1),
        "abs" => ("abs", 1),
        "pow" | "power" => ("pow", 2),
        "min" => ("min", 0),
        "max" => ("max", 0),
        "floor" => ("floor", 1),
        "ceil" | "ceiling" => ("ceil", 1),
        "sin" => ("sin", 1),
        "cos" => ("cos", 1),
        "tan" => ("tan", 1),
        _ => return None,
    })
}

#[derive(Debug, Clone, PartialEq)]
enum Tok {
    Num(f64),
    Id(String),
    Op(char),
    LP,
    RP,
    Comma,
}

fn lex(s: &str) -> Result<Vec<Tok>, String> {
    let c: Vec<char> = s.chars().collect();
    let mut i = 0;
    let mut out = vec![];
    while i < c.len() {
        let ch = c[i];
        if ch.is_whitespace() {
            i += 1;
        } else if ch.is_ascii_digit() || (ch == '.' && i + 1 < c.len() && c[i + 1].is_ascii_digit()) {
            let st = i;
            while i < c.len() && c[i].is_ascii_digit() {
                i += 1;
            }
            if i < c.len() && c[i] == '.' {
                i += 1;
                while i < c.len() && c[i].is_ascii_digit() {
                    i += 1;
                }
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
            let t: String = c[st..i].iter().collect();
            out.push(Tok::Num(t.parse::<f64>().map_err(|_| tr!("bad number '{}'", "nombre invalide « {} »", "número inválido '{}'", t))?));
        } else if ch.is_alphabetic() || ch == '_' {
            let st = i;
            while i < c.len() && (c[i].is_alphanumeric() || c[i] == '_') {
                i += 1;
            }
            out.push(Tok::Id(c[st..i].iter().collect()));
        } else {
            match ch {
                '+' | '-' | '*' | '/' | '^' => out.push(Tok::Op(ch)),
                '(' => out.push(Tok::LP),
                ')' => out.push(Tok::RP),
                ',' => out.push(Tok::Comma),
                _ => return Err(tr!("unexpected character '{}'", "caractère inattendu « {} »", "carácter inesperado '{}'", ch)),
            }
            i += 1;
        }
    }
    Ok(out)
}

struct P {
    t: Vec<Tok>,
    i: usize,
}

impl P {
    fn peek(&self) -> Option<&Tok> {
        self.t.get(self.i)
    }
    fn add(&mut self) -> Result<Expr, String> {
        let mut l = self.mul()?;
        while let Some(Tok::Op(o @ ('+' | '-'))) = self.peek().cloned() {
            self.i += 1;
            let r = self.mul()?;
            l = Expr::Bin(o, Box::new(l), Box::new(r));
        }
        Ok(l)
    }
    fn mul(&mut self) -> Result<Expr, String> {
        let mut l = self.unary()?;
        while let Some(Tok::Op(o @ ('*' | '/'))) = self.peek().cloned() {
            self.i += 1;
            let r = self.unary()?;
            l = Expr::Bin(o, Box::new(l), Box::new(r));
        }
        Ok(l)
    }
    fn unary(&mut self) -> Result<Expr, String> {
        match self.peek() {
            Some(Tok::Op('-')) => {
                self.i += 1;
                Ok(Expr::Neg(Box::new(self.unary()?)))
            }
            Some(Tok::Op('+')) => {
                self.i += 1;
                self.unary()
            }
            _ => self.pow(),
        }
    }
    fn pow(&mut self) -> Result<Expr, String> {
        let base = self.atom()?;
        if let Some(Tok::Op('^')) = self.peek() {
            self.i += 1;
            let e = self.unary()?; // right-assoc, allows a^-b
            return Ok(Expr::Bin('^', Box::new(base), Box::new(e)));
        }
        Ok(base)
    }
    fn atom(&mut self) -> Result<Expr, String> {
        match self.t.get(self.i).cloned() {
            Some(Tok::Num(x)) => {
                self.i += 1;
                Ok(Expr::Num(x))
            }
            Some(Tok::Id(n)) => {
                self.i += 1;
                if let Some(Tok::LP) = self.peek() {
                    self.i += 1;
                    let mut args = vec![];
                    if let Some(Tok::RP) = self.peek() {
                        self.i += 1;
                    } else {
                        loop {
                            args.push(self.add()?);
                            match self.peek() {
                                Some(Tok::Comma) => self.i += 1,
                                Some(Tok::RP) => {
                                    self.i += 1;
                                    break;
                                }
                                _ => return Err(tr!("expected ')' or ','", "« ) » ou « , » attendu", "se esperaba ')' o ','")),
                            }
                        }
                    }
                    let (cn, ar) = canon_fn(&n).ok_or_else(|| tr!("unknown function '{}'", "fonction inconnue « {} »", "función desconocida '{}'", n))?;
                    if (ar > 0 && args.len() != ar) || (ar == 0 && args.is_empty()) {
                        return Err(tr!("wrong number of arguments for '{}'", "nombre d'arguments incorrect pour « {} »", "número de argumentos incorrecto para '{}'", n));
                    }
                    Ok(Expr::Call(cn.to_string(), args))
                } else {
                    Ok(Expr::Var(n))
                }
            }
            Some(Tok::LP) => {
                self.i += 1;
                let e = self.add()?;
                if self.peek() != Some(&Tok::RP) {
                    return Err(tr!("missing ')'", "« ) » manquante", "falta ')'"));
                }
                self.i += 1;
                Ok(e)
            }
            Some(t) => Err(tr!("unexpected token {:?}", "élément inattendu {:?}", "elemento inesperado {:?}", t)),
            None => Err(tr!("unexpected end of expression", "fin d'expression inattendue", "fin de expresión inesperado")),
        }
    }
}

impl Expr {
    /// Parse an infix expression.
    pub fn parse(s: &str) -> Result<Expr, String> {
        let t = lex(s)?;
        if t.is_empty() {
            return Err(tr!("empty expression", "expression vide", "expresión vacía"));
        }
        let mut p = P { t, i: 0 };
        let e = p.add()?;
        if p.i != p.t.len() {
            return Err(tr!("unexpected token {:?}", "élément inattendu {:?}", "elemento inesperado {:?}", p.t[p.i]));
        }
        Ok(e)
    }

    /// Collect identifiers used (not function names).
    pub fn variables(&self, out: &mut BTreeSet<String>) {
        match self {
            Expr::Num(_) => {}
            Expr::Var(v) => {
                out.insert(v.clone());
            }
            Expr::Neg(a) => a.variables(out),
            Expr::Bin(_, a, b) => {
                a.variables(out);
                b.variables(out);
            }
            Expr::Call(_, a) => a.iter().for_each(|x| x.variables(out)),
        }
    }

    /// Rename variables (used for SBML local parameters).
    pub fn rename(&self, map: &HashMap<String, String>) -> Expr {
        match self {
            Expr::Num(x) => Expr::Num(*x),
            Expr::Var(v) => Expr::Var(map.get(v).cloned().unwrap_or_else(|| v.clone())),
            Expr::Neg(a) => Expr::Neg(Box::new(a.rename(map))),
            Expr::Bin(o, a, b) => Expr::Bin(*o, Box::new(a.rename(map)), Box::new(b.rename(map))),
            Expr::Call(n, a) => Expr::Call(n.clone(), a.iter().map(|x| x.rename(map)).collect()),
        }
    }

    /// Evaluate with a variable resolver. `pi` and `exponentiale` are built in.
    pub fn eval(&self, env: &dyn Fn(&str) -> Option<f64>) -> Result<f64, String> {
        Ok(match self {
            Expr::Num(x) => *x,
            Expr::Var(v) => match env(v) {
                Some(x) => x,
                None => match v.as_str() {
                    "pi" => std::f64::consts::PI,
                    "exponentiale" => std::f64::consts::E,
                    _ => return Err(tr!("undefined identifier '{}'", "identifiant non défini « {} »", "identificador no definido '{}'", v)),
                },
            },
            Expr::Neg(a) => -a.eval(env)?,
            Expr::Bin(o, a, b) => apply_bin(*o, a.eval(env)?, b.eval(env)?),
            Expr::Call(n, a) => {
                let v: Result<Vec<f64>, String> = a.iter().map(|x| x.eval(env)).collect();
                apply_fn(n, &v?)
            }
        })
    }

    /// Top-level `a - b` split, if any.
    pub(crate) fn split_sub(&self) -> Option<(&Expr, &Expr)> {
        match self {
            Expr::Bin('-', a, b) => Some((a, b)),
            _ => None,
        }
    }
}

pub(crate) fn apply_bin(o: char, x: f64, y: f64) -> f64 {
    match o {
        '+' => x + y,
        '-' => x - y,
        '*' => x * y,
        '/' => x / y,
        _ => x.powf(y),
    }
}

pub(crate) fn apply_fn(n: &str, a: &[f64]) -> f64 {
    match n {
        "exp" => a[0].exp(),
        "ln" => a[0].ln(),
        "log10" => a[0].log10(),
        "sqrt" => a[0].sqrt(),
        "abs" => a[0].abs(),
        "pow" => a[0].powf(a[1]),
        "min" => a.iter().cloned().fold(f64::INFINITY, f64::min),
        "max" => a.iter().cloned().fold(f64::NEG_INFINITY, f64::max),
        "floor" => a[0].floor(),
        "ceil" => a[0].ceil(),
        "sin" => a[0].sin(),
        "cos" => a[0].cos(),
        "tan" => a[0].tan(),
        _ => f64::NAN,
    }
}

fn prec(e: &Expr) -> u8 {
    match e {
        Expr::Bin('+' | '-', ..) => 1,
        Expr::Bin('*' | '/', ..) => 2,
        Expr::Neg(_) => 3,
        Expr::Bin('^', ..) => 4,
        Expr::Num(x) if *x < 0.0 => 3,
        _ => 5,
    }
}

impl std::fmt::Display for Expr {
    /// Antimony infix form, parseable by [`Expr::parse`].
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        fn wrap(e: &Expr, need: bool) -> String {
            if need {
                format!("({})", e)
            } else {
                e.to_string()
            }
        }
        match self {
            Expr::Num(x) => write!(f, "{}", x),
            Expr::Var(v) => write!(f, "{}", v),
            Expr::Neg(a) => write!(f, "-{}", wrap(a, prec(a) < 3)),
            Expr::Bin(o, a, b) => {
                let p = prec(self);
                let (la, lb) = match o {
                    '+' => (prec(a) < p, prec(b) < p),
                    '-' => (prec(a) < p, prec(b) <= p),
                    '*' => (prec(a) < p, prec(b) <= p),
                    '/' => (prec(a) < p, prec(b) <= p),
                    _ => (prec(a) <= p, prec(b) < 3),
                };
                let sp = if matches!(o, '^') { "" } else { " " };
                write!(f, "{}{sp}{}{sp}{}", wrap(a, la), o, wrap(b, lb))
            }
            Expr::Call(n, a) => {
                write!(f, "{}(", n)?;
                for (i, x) in a.iter().enumerate() {
                    if i > 0 {
                        write!(f, ", ")?;
                    }
                    write!(f, "{}", x)?;
                }
                write!(f, ")")
            }
        }
    }
}

/// Expression with identifiers resolved to slots of a value vector.
#[derive(Debug, Clone)]
pub(crate) enum CExpr {
    Num(f64),
    Slot(usize),
    Neg(Box<CExpr>),
    Bin(char, Box<CExpr>, Box<CExpr>),
    Call(&'static str, Vec<CExpr>),
}

impl CExpr {
    pub fn compile(e: &Expr, names: &HashMap<String, usize>) -> Result<CExpr, String> {
        Ok(match e {
            Expr::Num(x) => CExpr::Num(*x),
            Expr::Var(v) => match names.get(v) {
                Some(&i) => CExpr::Slot(i),
                None => match v.as_str() {
                    "pi" => CExpr::Num(std::f64::consts::PI),
                    "exponentiale" => CExpr::Num(std::f64::consts::E),
                    _ => return Err(tr!("undefined identifier '{}'", "identifiant non défini « {} »", "identificador no definido '{}'", v)),
                },
            },
            Expr::Neg(a) => CExpr::Neg(Box::new(Self::compile(a, names)?)),
            Expr::Bin(o, a, b) => CExpr::Bin(*o, Box::new(Self::compile(a, names)?), Box::new(Self::compile(b, names)?)),
            Expr::Call(n, a) => {
                let (cn, _) = canon_fn(n).ok_or_else(|| tr!("unknown function '{}'", "fonction inconnue « {} »", "función desconocida '{}'", n))?;
                CExpr::Call(cn, a.iter().map(|x| Self::compile(x, names)).collect::<Result<_, _>>()?)
            }
        })
    }
    pub fn eval(&self, v: &[f64]) -> f64 {
        match self {
            CExpr::Num(x) => *x,
            CExpr::Slot(i) => v[*i],
            CExpr::Neg(a) => -a.eval(v),
            CExpr::Bin(o, a, b) => apply_bin(*o, a.eval(v), b.eval(v)),
            CExpr::Call(n, a) => {
                let args: Vec<f64> = a.iter().map(|x| x.eval(v)).collect();
                apply_fn(n, &args)
            }
        }
    }
}
