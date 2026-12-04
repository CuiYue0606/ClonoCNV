# Reference files

[`calculatecounts.R`](../scripts/calculatecounts.R) uses a mappability BigWig and a blacklist BED file for the genome assembly selected on the command line. Download the two files for your assembly and save them in `reference/` using the exact filenames below. Keep the blacklist files gzip-compressed.

| Genome assembly | Required filename | Download source |
| --- | --- | --- |
| hg19 (GRCh37) | `hg19_mappability.bw` | [UCSC ENCODE 100-mer mappability track](https://hgdownload.soe.ucsc.edu/goldenPath/hg19/encodeDCC/wgEncodeMapability/wgEncodeCrgMapabilityAlign100mer.bigWig) |
| hg19 (GRCh37) | `hg19_blacklist.bed.gz` | [ENCODE hg19 DAC exclusion regions (ENCFF001TDO)](https://www.encodeproject.org/files/ENCFF001TDO/) |
| hg38 (GRCh38) | `hg38_mappability.bw` | [UCSC Umap 100-mer multi-read mappability track](https://hgdownload.soe.ucsc.edu/gbdb/hg38/hoffmanMappability/k100.Umap.MultiTrackMappability.bw) |
| hg38 (GRCh38) | `hg38_blacklist.bed.gz` | [ENCODE GRCh38 unified blacklist (ENCFF356LFX)](https://www.encodeproject.org/files/ENCFF356LFX/) |

For each blacklist, use the download button on its ENCODE file page and save the file under the required filename in the table.

To store the annotation files elsewhere, set the `CLONOCNV_REFERENCE_DIR` environment variable to that directory and use the same filenames.

## Reference FASTA

Pass the **uncompressed FASTA used to align the input BAM files** as the third argument to `calculatecounts.R`. The assembly selected on the command line and the annotation files must match that FASTA. The BAM headers and FASTA must use matching chromosome names and lengths, with UCSC-style names such as `chr1`, `chrX`, and `chrY` for the chromosomes to be counted.
