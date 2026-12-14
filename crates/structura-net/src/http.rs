//! Minimal blocking HTTP layer: shared agent, User-Agent, 15 s timeouts,
//! global rate limiter for PubChem (<= 5 requests/s) and status mapping.
use crate::NetError;
use std::sync::{Mutex, OnceLock};
use std::time::{Duration, Instant};

const USER_AGENT: &str = "Structura/0.1 (molecular modeling app)";
/// PubChem policy: at most 5 requests per second.
const MIN_INTERVAL: Duration = Duration::from_millis(210);

fn agent() -> &'static ureq::Agent {
    static AGENT: OnceLock<ureq::Agent> = OnceLock::new();
    AGENT.get_or_init(|| {
        ureq::Agent::config_builder()
            .timeout_global(Some(Duration::from_secs(15)))
            .user_agent(USER_AGENT)
            .http_status_as_error(false)
            .build()
            .into()
    })
}

fn throttle() {
    static LAST: Mutex<Option<Instant>> = Mutex::new(None);
    let mut slot = LAST.lock().unwrap_or_else(|e| e.into_inner());
    if let Some(prev) = *slot {
        let elapsed = prev.elapsed();
        if elapsed < MIN_INTERVAL {
            std::thread::sleep(MIN_INTERVAL - elapsed);
        }
    }
    *slot = Some(Instant::now());
}

pub(crate) fn status_error(code: u16) -> NetError {
    match code {
        400 | 404 => NetError::NotFound,
        429 | 503 => NetError::RateLimited,
        c => NetError::Network(format!("HTTP {c}")),
    }
}

fn finish(res: Result<ureq::http::Response<ureq::Body>, ureq::Error>) -> Result<String, NetError> {
    let mut resp = res.map_err(|e| NetError::Network(e.to_string()))?;
    let code = resp.status().as_u16();
    if code >= 400 {
        return Err(status_error(code));
    }
    resp.body_mut()
        .read_to_string()
        .map_err(|e| NetError::Network(e.to_string()))
}

fn is_pubchem(url: &str) -> bool {
    url.contains("pubchem.ncbi.nlm.nih.gov")
}

pub(crate) fn get(url: &str) -> Result<String, NetError> {
    if is_pubchem(url) {
        throttle();
    }
    finish(agent().get(url).call())
}

/// POST an `application/x-www-form-urlencoded` body with a single field.
pub(crate) fn post_form(url: &str, key: &str, value: &str) -> Result<String, NetError> {
    if is_pubchem(url) {
        throttle();
    }
    finish(agent().post(url).send_form([(key, value)]))
}

/// Percent-encode everything except RFC 3986 unreserved characters.
pub(crate) fn encode(s: &str) -> String {
    let mut out = String::with_capacity(s.len());
    for b in s.bytes() {
        if b.is_ascii_alphanumeric() || matches!(b, b'-' | b'_' | b'.' | b'~') {
            out.push(b as char);
        } else {
            out.push_str(&format!("%{b:02X}"));
        }
    }
    out
}
