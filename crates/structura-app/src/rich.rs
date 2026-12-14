//! Texte riche : indices et exposants via `LayoutJob` (formules, équations, charges).

use egui::text::{LayoutJob, TextFormat};
use egui::{Align, Color32, FontId};

#[derive(Clone, Copy, PartialEq, Eq)]
pub enum Sc {
    Normal,
    Sub,
    Sup,
}

pub fn push(job: &mut LayoutJob, text: &str, sc: Sc, size: f32, color: Color32) {
    let (sz, va) = match sc {
        Sc::Normal => (size, Align::BOTTOM),
        Sc::Sub => (size * 0.68, Align::BOTTOM),
        Sc::Sup => (size * 0.68, Align::TOP),
    };
    job.append(
        text,
        0.0,
        TextFormat { font_id: FontId::proportional(sz), color, valign: va, ..Default::default() },
    );
}

/// Formule brute (« C6H12O6 », « SO4^2- », « Fe3+ ») -> indices/exposants.
pub fn formula_job(text: &str, size: f32, color: Color32) -> LayoutJob {
    let mut job = LayoutJob::default();
    let chars: Vec<char> = text.chars().collect();
    let mut buf = String::new();
    let flush = |job: &mut LayoutJob, buf: &mut String| {
        if !buf.is_empty() {
            push(job, buf, Sc::Normal, size, color);
            buf.clear();
        }
    };
    // charge de fin de chaîne : \d*[+-]
    let mut charge_start = chars.len();
    if let Some(&last) = chars.last() {
        if last == '+' || last == '-' {
            let mut j = chars.len() - 1;
            while j > 0 && chars[j - 1].is_ascii_digit() {
                j -= 1;
            }
            if j > 0 && (chars[j - 1].is_alphabetic() || chars[j - 1] == ')' || chars[j - 1] == ']') {
                charge_start = j;
            } else if j > 0 && chars[j - 1] == '^' {
                charge_start = j - 1;
            }
        }
    }
    let mut i = 0;
    while i < chars.len() {
        let ch = chars[i];
        if i == charge_start {
            flush(&mut job, &mut buf);
            let s: String = chars[i..].iter().filter(|c| **c != '^' && **c != '{' && **c != '}').collect();
            let s = s.replace('-', "−");
            push(&mut job, &s, Sc::Sup, size, color);
            break;
        }
        if ch == '^' {
            flush(&mut job, &mut buf);
            i += 1;
            let mut s = String::new();
            if i < chars.len() && chars[i] == '{' {
                i += 1;
                while i < chars.len() && chars[i] != '}' {
                    s.push(chars[i]);
                    i += 1;
                }
                i += 1;
            } else {
                while i < chars.len() && (chars[i].is_ascii_digit() || chars[i] == '+' || chars[i] == '-') {
                    s.push(chars[i]);
                    i += 1;
                    if s.ends_with('+') || s.ends_with('-') {
                        break;
                    }
                }
            }
            let s = s.replace('-', "−");
            push(&mut job, &s, Sc::Sup, size, color);
            continue;
        }
        if ch.is_ascii_digit() && is_sub_context(&chars, i) {
            flush(&mut job, &mut buf);
            let mut s = String::new();
            while i < chars.len() && chars[i].is_ascii_digit() && i != charge_start {
                s.push(chars[i]);
                i += 1;
            }
            push(&mut job, &s, Sc::Sub, size, color);
            continue;
        }
        buf.push(ch);
        i += 1;
    }
    flush(&mut job, &mut buf);
    job
}

/// Vrai si le chiffre en `i` suit (directement ou via d'autres chiffres) une lettre ou une parenthèse.
fn is_sub_context(chars: &[char], i: usize) -> bool {
    let mut j = i;
    while j > 0 && chars[j - 1].is_ascii_digit() {
        j -= 1;
    }
    j > 0 && (chars[j - 1].is_alphabetic() || chars[j - 1] == ')' || chars[j - 1] == ']')
}

/// Étiquette d'atome : symbole + H (+ indice) + charge en exposant.
/// `h_left` : écrire « HO » (H avant le symbole) plutôt que « OH ».
pub fn atom_label_job(sym: &str, h: u32, charge: i32, h_left: bool, size: f32, color: Color32) -> LayoutJob {
    let mut job = LayoutJob::default();
    let push_h = |job: &mut LayoutJob| {
        if h > 0 {
            push(job, "H", Sc::Normal, size, color);
            if h > 1 {
                push(job, &h.to_string(), Sc::Sub, size, color);
            }
        }
    };
    if h_left {
        push_h(&mut job);
    }
    push(&mut job, sym, Sc::Normal, size, color);
    if !h_left {
        push_h(&mut job);
    }
    if charge != 0 {
        let mag = charge.unsigned_abs();
        let s = format!("{}{}", if mag > 1 { mag.to_string() } else { String::new() }, if charge > 0 { "+" } else { "−" });
        push(&mut job, &s, Sc::Sup, size, color);
    }
    job
}
