//! Canonical parsing of the method names that the public API accepts as strings.
//!
//! # Why (blocker C-H3)
//!
//! Several public entry points take a `method: &str`. Every binding used to
//! parse that string with its own `match`, and the copies drifted apart:
//!
//! * the orbital mesh accepted nine aliases but its error message listed
//!   four,
//! * the DOS multimethod had the same `match` three times (Python, WASM,
//!   CLI),
//! * the IR broadening fell back to **Lorentzian** for anything that was not
//!   `"gaussian"`, so the typo `gauassian` silently changed the line shape
//!   instead of reporting it.
//!
//! The parsing now lives in the core, next to the enum it produces, and
//! every binding calls [`str::parse`]. The error is the same everywhere:
//!
//! ```text
//! Invalid method 'gauassian'. Supported: 'gaussian', 'lorentzian'.
//! ```
//!
//! The message style is the one the crate uses everywhere else (blocker
//! C-H9): what failed, the offending value, and the full list of accepted
//! values.

/// Build the canonical error message for an unknown method name.
///
/// `<what> '<actual value>'. Supported: 'a', 'b', 'c'.`
pub fn unknown_method(what: &str, value: &str, supported: &[&str]) -> String {
    let list = supported
        .iter()
        .map(|s| format!("'{s}'"))
        .collect::<Vec<_>>()
        .join(", ");
    format!("Invalid {what} '{value}'. Supported: {list}.")
}

/// The canonical error for an unknown method name.
pub fn invalid_method(value: &str, supported: &[&str]) -> String {
    unknown_method("method", value, supported)
}

/// Match a method name against a list of accepted spellings.
///
/// The comparison is case-insensitive; the first spelling that matches wins.
/// The error lists the *canonical* names, not the aliases.
pub fn match_method<'a>(
    value: &str,
    table: &[(&'a str, &'a str)],
    supported: &[&str],
) -> Result<&'a str, String> {
    let lowered = value.to_ascii_lowercase();
    for (alias, canonical) in table {
        if *alias == lowered {
            return Ok(canonical);
        }
    }
    Err(invalid_method(value, supported))
}
