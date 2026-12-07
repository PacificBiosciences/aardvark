use std::fs::File;
use std::io::Write;
use std::path::Path;

use crate::phase_solver::SwitchEvent;
use crate::writers::shared_header::create_generic_header;

/// Writes the shared header and one TSV row per state change.
/// # Arguments
/// * `events` - state changes in output order
/// * `filename` - output path
/// # Errors
/// * if the file cannot be created or written
pub fn write_switches(events: &[SwitchEvent], filename: &Path) -> anyhow::Result<()> {
    // create a base writer and add the shared header
    let mut file = File::create(filename)?;
    file.write_all(create_generic_header().as_bytes())?;
    file.write_all(b"\n")?;
    file.flush()?;

    // one row per state change
    let mut writer = csv::WriterBuilder::new()
        .delimiter(b'\t')
        .from_writer(file);
    for event in events {
        writer.serialize(event)?;
    }
    writer.flush()?;
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::phase_solver::{SwitchEvent, SwitchType};

    /// The file starts with the shared header, then one TSV row per state change.
    #[test]
    fn test_switches_start_with_shared_header() {
        let path = std::env::temp_dir().join(format!("phase_switches_{}.tsv", std::process::id()));
        let events = vec![SwitchEvent::new("chr1", 10, 21, SwitchType::SwitchFlip)];
        write_switches(&events, &path).unwrap();
        let text = std::fs::read_to_string(&path).unwrap();
        let _ = std::fs::remove_file(&path);

        let mut lines = text.lines();
        assert!(lines.next().unwrap().starts_with("##aardvark_version="));
        assert!(lines.next().unwrap().starts_with("##datetime="));
        assert!(lines.next().unwrap().starts_with("##command="));
        assert_eq!(lines.next().unwrap(), "chromosome\tstart\tend\tswitch_type");
        assert_eq!(lines.next().unwrap(), "chr1\t10\t21\tswitchflip");
        assert!(lines.next().is_none());
    }
}
