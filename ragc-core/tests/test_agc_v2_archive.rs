/// An archive of format 2, written by C++ AGC 2.1 (`agc create -k 17 -s 1000 -t 1 -d -o agc21.agc s1.fa s2.fa`),
/// decompresses to its input FASTA files.
use ragc_core::{Decompressor, DecompressorConfig, CNV_NUM};

#[test]
fn agc_2_1_archive_matches_its_fasta() {
    let dir = concat!(env!("CARGO_MANIFEST_DIR"), "/tests/data/agc21");
    let mut dec = Decompressor::open(
        &format!("{dir}/agc21.agc"),
        DecompressorConfig { verbosity: 0 },
    )
    .unwrap();
    assert_eq!(dec.list_samples(), vec!["s1", "s2"]);
    for sample in ["s1", "s2"] {
        let fasta = std::fs::read_to_string(format!("{dir}/{sample}.fa")).unwrap();
        for record in fasta.split('>').skip(1) {
            let (name, seq) = record.split_once('\n').unwrap();
            let contig: Vec<u8> = dec
                .get_contig(sample, name)
                .unwrap()
                .iter()
                .map(|&b| CNV_NUM[b as usize])
                .collect();
            assert_eq!(
                String::from_utf8(contig).unwrap(),
                seq.replace('\n', ""),
                "{sample} {name}"
            );
            assert_eq!(
                dec.get_contig_length(sample, name).unwrap(),
                seq.replace('\n', "").len()
            );
        }
    }
}

#[test]
fn write_samples_fasta_writes_every_sample() {
    let dir = concat!(env!("CARGO_MANIFEST_DIR"), "/tests/data/agc21");
    let records = |fasta: String| -> Vec<(String, String)> {
        let split = |r: &str| {
            r.split_once('\n')
                .map(|(n, s)| (n.into(), s.replace('\n', "")))
        };
        fasta
            .split('>')
            .skip(1)
            .map(|r| split(r).unwrap())
            .collect()
    };
    let out = tempfile::NamedTempFile::new().unwrap();
    let config = DecompressorConfig { verbosity: 0 };
    let mut dec = Decompressor::open(&format!("{dir}/agc21.agc"), config).unwrap();
    dec.write_samples_fasta(&["s1".into(), "s2".into()], out.path())
        .unwrap();
    let mut expected = records(std::fs::read_to_string(format!("{dir}/s1.fa")).unwrap());
    expected.extend(records(
        std::fs::read_to_string(format!("{dir}/s2.fa")).unwrap(),
    ));
    assert_eq!(
        records(std::fs::read_to_string(out.path()).unwrap()),
        expected
    );
}
