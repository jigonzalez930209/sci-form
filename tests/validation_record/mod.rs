//! Writes the measured metrics to `target/validation/{ficha}.json`, which
//! `scripts/validation/collect.py` merges into `reports/validation/summary.json`.

use serde_json::Value;
use std::path::Path;

/// Add `row` to the file of its ficha, in place of a previous row with the same observable.
/// Tests of one or several binaries may write to one file at the same time, so it is locked.
pub fn merge_row(row: Value) {
    let dir = Path::new(env!("CARGO_MANIFEST_DIR")).join("target/validation");
    std::fs::create_dir_all(&dir).expect("create target/validation");
    let lock = std::fs::File::create(dir.join(".lock")).expect("create the lock file");
    lock.lock().expect("lock target/validation");
    let ficha = row["ficha"].as_str().expect("a row has a ficha");
    let path = dir.join(format!("{ficha}.json"));
    let mut rows = match std::fs::read_to_string(&path).map(|text| serde_json::from_str(&text)) {
        Ok(Ok(Value::Array(rows))) => rows,
        Ok(Ok(other)) => vec![other],
        _ => Vec::new(),
    };
    rows.retain(|old| old["observable"] != row["observable"]);
    rows.push(row);
    std::fs::write(&path, Value::Array(rows).to_string()).expect("write the validation row");
}
