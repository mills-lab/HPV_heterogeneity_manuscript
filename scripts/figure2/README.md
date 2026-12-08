Instruction on how to replicate detect duplication structures:

Inputs are the SearcHPV results for each sample (`{sample}_hpv16/`), aligned to hg38 without the `chr` prefix. Samples are listed in `sample.txt`. `r.sh` runs steps 1–4 in order (`sbatch r.sh`). All copy numbers (CN) are normalized to MAP2K4, which is treated as CN = 2.

1. **Read depth** (`r.sh`). Run samtools on the SearcHPV Step 1 alignment `{sample}_hpv16/alignment/alignment.RG.indelre.mkdup.sort.bam`:
   - `samtools depth -Q 50` gives the per-base depth, counting only reads with MAPQ ≥ 50.
   - `samtools stats -q 50 -d` gives the alignment stats, with duplicates removed.

   Output: `readDepth/{sample}_read_depth.txt` and `readDepth/{sample}_stats.txt`.

2. **Background depth** (`house_keep_gene.py`). For every sample, sum the depth (D) and count the covered bases (L) in E2F2, CD52, MAP2K4 and PPM1D (hg38). The read number is taken from line 10 of `{sample}_stats.txt`. Only MAP2K4 is used downstream:

   `b = D_MAP2K4 / L_MAP2K4`

   Output: `readDepthAll.txt` (`sample  D1,D2,D3,D4  L1,L2,L3,L4`) and `readNumAll.txt` (`sample  read_number`).

3. **Depth CN around each integration** (`bg_cov_at_ins_cl.py`). Integration sites (`chr.pos`) come from `{sample}_hpv16/call_fusion_virus/filteredSelectedContig.pickle`. For every base within ±50 bp of a site:

   `CN_depth = 2 * depth / b`

   Output: `clusterReadDepth/{sample}/{pos}_read_depth.txt` (`chro  site  newCov`). This step is slow, because the whole depth file is read once per site. Set `OUTPUT_DIR` to `integration_type/clusterReadDepth` so that step 4 can find these files.

4. **Integration type** (`Type.py`).
   - Split-read CN for every breakpoint in `{sample}_hpv16/call_fusion/*genome_fusion.sort.txt`:

     `CN_sp = 2 * split_reads / b`

     If a breakpoint appears more than once, the max is kept. These values are saved to `clusterReadDepth/{sample}/sp_ins.txt`.
   - For each integration site:
     - sp CN = `CN_sp` at exactly the same position
     - depth CN = max `CN_depth` in its ±50 bp file from step 3
   - Clustering: on each chromosome, sort the sites and cut wherever the gap between two neighbouring sites is > 500 kb. Every piece becomes a cluster: the first one, the last one and all the ones in between. For example, sites at 0.1, 0.4, 0.8, 2.0, 2.3 and 5.0 Mb give three clusters: {0.1, 0.4, 0.8}, {2.0, 2.3} and {5.0}. A cluster can span more than 500 kb in total, as long as no single gap is > 500 kb.
   - A cluster is a duplication structure when all of the following hold (same as `defineDup(1, 2, 1)` in `detect_duplication_structures.ipynb`):
     - number of sites > 1
     - `round(max sp CN) > 1`
     - `round(max depth CN) > 2`
   - Sample type:
     - **Type0**: no integration sites
     - **Type2**: at least one duplication structure
     - **Type1**: no duplication structure and no missing values
     - **Not classified**: no duplication structure but some values missing, or input files missing

   Output, in `integration_type/`:
   - `duplication_structure_sample_classification2.csv`: type for each sample
   - `duplication_structure_details2.csv`: sites, span and CN values for each duplication structure
   - `sp_ins_generation_summary2.csv`: MAP2K4 depth and `sp_ins.txt` status for each sample
