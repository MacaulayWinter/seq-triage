# Candidate studies for ISCA job 5 (real study through triage, then resistome)

Checked 2026-12-15 against ENA's run tables (`filereport`, a small text table; no reads were
downloaded). **Checked** below means the run table: counts, layout, library fields, instrument,
read pairs, FASTQ sizes. **Not verified** means everything else: what the samples are beyond
ENA's labels, how the study was designed, whether the reads carry original names (DDBJ-hosted
runs often do not), and what triage will say. Sizes are for all the samples that pass the
builder's filters (Illumina, paired, WGS, METAGENOMIC); `--max-samples N` picks a seeded subset
and the size falls in proportion.

Why this list exists: the two studies named in the planning note were not usable as written.
PRJNA1030952 is 31,905 single-cell amplification runs (WGA, not shotgun), and PRJDB38115 has 928
runs, mostly wastewater RNA-seq, with only 61 shotgun runs (usable only with the builder's filter;
it looks virus-focused (not verified), so it is not ranked).

| Rank | Study | What it is (ENA title) | Samples | Depth (read pairs per sample) | FASTQ | Why it suits |
|---|---|---|---|---|---|---|
| 1 | **PRJEB44119** | Gut colonisation by ESBL-producing *E. coli* in Dutch adults, matched case-control, human stool | 101 samples, 102 runs (one sample sequenced twice) | median 8.3 M, range 5.1-124 M; NextSeq 500, 2x75 | 91 GB (about 55 GB at `--max-samples 60`) | Human gut, so the host-removal step does real work. Resistance is the study's subject. Case-control metadata is there for later. Every sample is deep enough to pass, so left-outs will come from triage's type call, not from thin data. The one two-run sample exercises the lanes path if the subset contains it |
| 2 | **PRJEB42151** | Metaomics of proteolysis in ulcerative colitis severity, human stool | 40 shotgun runs (80 amplicon runs in the same study are dropped by the filter, a test of the filter) | median 8.4 M, range 32 thousand-17 M; 6 runs under 2 M; HiSeq 2500, 2x151 | 30 GB | The cheapest and the one with natural bad samples: thin samples should FAIL triage and be left out by resistome, which is the handoff's point. Smallest legitimate size (40). Good first choice if disk or time is tight |
| 3 | **PRJEB45516** | ARGs and virulence genes in extracellular DNA across wastewater treatment, KAUST | 60 samples | median 26 M, range 14-84 M; HiSeq 4000, 2x75 | 144 GB (about 96 GB at 40 samples) | Environmental, resistance-focused, the deepest of the list: best test of real depth and of the 16S and DIAMOND time. Little host. Extracellular DNA may make triage's type call uncertain, which is itself informative |
| 4 | **PRJDB15798** | Stool preservation for microbiota and metabolites, human stool, DDBJ-hosted | 60 samples | median 16 M, range 13-20 M; HiSeq X Ten, 2x150 | 114 GB | Even depth, 2x150. DDBJ runs often lose read-name information, so triage may call the platform at medium confidence (the known A1 case): a realistic test of "WARN, not PASS". Not verified whether these reads are affected |
| 5 | **PRJNA1494921** | Metagenomes of loop-designed laboratory bioreactors (Helmholtz Centre for Environmental Research) | 87 samples | median 16 M, range 9.7-40 M; NovaSeq 6000, 2x150 | 237 GB (about 110 GB at 40 samples) | Largest and least resistome-relevant (lab bioreactors). Only if a big, many-sample table is wanted |

Recommendation: **PRJEB44119 at `--max-samples 60`** (about 55 GB), or PRJEB42151 if you want the
cheapest run with real left-out samples first. The decision is the user's.

Notes for any choice:
- Human stool is public data and the reads are not published by seq-triage, but the work folders
  hold copies: delete them after collecting the tables (human reads are personal data).
- No study here has a planted truth, so the run shows robustness, speed and plausibility only,
  never correctness (as the job list says).
- Re-run the builder with `--accession` to get today's table; ENA can change a study.
