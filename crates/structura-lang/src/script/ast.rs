//! AST of Structura-Pipe. Pipes are desugared by the parser:
//! `a | f(x)` becomes `f(a, x)`.

#[derive(Debug, Clone, PartialEq)]
pub enum Expr {
    Num(f64),
    Str(String),
    Ident(String),
    List(Vec<Expr>),
    Call(Call),
    /// `expr as "Name"`
    As(Box<Expr>, String),
}

#[derive(Debug, Clone, PartialEq)]
pub struct Call {
    pub name: String,
    pub args: Vec<Arg>,
}

#[derive(Debug, Clone, PartialEq)]
pub struct Arg {
    /// `Some(key)` for `key=value` arguments.
    pub name: Option<String>,
    pub value: Expr,
}

#[derive(Debug, Clone, PartialEq)]
pub enum StmtKind {
    Assign(String, Expr),
    Expr(Expr),
    /// `env key=value ...`
    Env(Vec<(String, Expr)>),
    /// A line starting with `\ce{`.
    Equation(String),
}

#[derive(Debug, Clone, PartialEq)]
pub struct Stmt {
    /// 1-based source line.
    pub line: usize,
    pub kind: StmtKind,
}
