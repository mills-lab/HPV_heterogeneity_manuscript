#!/bin/bash
#SBATCH --job-name=depth
#SBATCH --account=remills0	
#SBATCH --partition=standard
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=150g
#SBATCH --time=300:00:00
#SBATCH --output=tri2.out
#SBATCH --error=tri2.err
#SBATCH --mail-type=FAIL,END
#SBATCH --mail-user=ppxinyi@umich.edu


###run samtools get status from alignment files from searcHPV results.
module load Bioinformatics
module load samtools

BASE_DIR="/scratch/chadbren_root/chadbren99/ppxinyi/15361/orignial_fastq_searcHPV_result2makeup"
OUT_DIR="${BASE_DIR}/readDepth"

mkdir -p "$OUT_DIR"

for sample_dir in "$BASE_DIR"/*_hpv16; do


    [[ -d "$sample_dir" ]] || continue

    sample=$(basename "$sample_dir")
    sample=${sample%_hpv16}

    bam="${sample_dir}/alignment/alignment.RG.indelre.mkdup.sort.bam"

    stats_output="${OUT_DIR}/${sample}_stats.txt"
    depth_output="${OUT_DIR}/${sample}_read_depth.txt"

    echo "========================================"
    echo "Sample: $sample"
    echo "BAM: $bam"
    echo "Stats output: $stats_output"
    echo "Depth output: $depth_output"
    echo "========================================"

    if [[ ! -s "$bam" ]]; then
        echo "[WARNING] BAM not found or empty: $bam"
        continue
    fi

    echo "Running samtools stats..."

    samtools stats \
        -q 50 \
        -d \
        "$bam" \
        > "$stats_output"

    echo "Running samtools depth..."

    samtools depth \
        -Q 50 \
        "$bam" \
        > "$depth_output"

    echo "Finished: $sample"

done

echo "All samples finished."

source ~/miniconda3/etc/profile.d/conda.sh
conda activate assembly
module load Bioinformatics
module load samtools

/home/ppxinyi/miniconda3/envs/assembly/bin/python /scratch/chadbren_root/chadbren99/ppxinyi/15361/integration_type/house_keep_gene.py


/home/ppxinyi/miniconda3/envs/assembly/bin/python /scratch/chadbren_root/chadbren99/ppxinyi/15361/integration_type/bg_cov_at_ins_cl.py

/home/ppxinyi/miniconda3/envs/assembly/bin/python /scratch/chadbren_root/chadbren99/ppxinyi/15361/integration_type/Type.py