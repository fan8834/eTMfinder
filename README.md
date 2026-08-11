## Usage

To run `etmfinder`, use the following command:

```bash
perl etmfinder.pl -q <miRNA_FILE> -l <LIBRARY_FILE>
```

### Arguments

- `<miRNA_FILE>`: A FASTA-formatted miRNA sequence file (`.fa` or `.fasta`).
- `<LIBRARY_FILE>`: A FASTA-formatted transcript library file (`.fa` or `.fasta`).

## Example

```bash
perl etmfinder.pl -q mirna/ath_miR159a.fa -l library/testlib_ath_miR159.fa
```
