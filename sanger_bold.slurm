#!/bin/bash
#SBATCH --time=06:00:00
#SBATCH --nodes=1
#SBATCH --ntasks=8
#SBATCH --account=saarman-np
#SBATCH --partition=saarman-np
#SBATCH --job-name=BLAST-Sanger-BOLD
#SBATCH -o sanger_bold_%j.out

# -----------------------------------------------------------------------------
# Sanger host reads vs. the local BOLD Chordata COI-5P database (Dec 2026).
# Same database, BLAST+ version and search settings as the amplicon contigs
# (6_BOLD_BLAST.slurm), so all host detections are identified the same way.
# Only differences from 6_BOLD_BLAST.slurm:
#   - input = Sanger_tarsalis_ungapped.fasta (made by make_sanger_fasta.R)
#   - output file name
#   - "qseq sseq" added to -outfmt so host_id_pipeline.R can calculate identity
#     excluding IUPAC ambiguity codes (adj_pid)
# Note: -perc_identity 90 (as for the contigs) means reads with no hit >= 90%
# return no rows; such reads already fall below the 95% genus threshold.
# -----------------------------------------------------------------------------

cd /uufs/chpc.utah.edu/common/home/saarman-group1/Bloodmeal-WNV/sanger_bold

module load blast/2.11.0

INFILE="Sanger_tarsalis_ungapped.fasta"
DataBASE="/uufs/chpc.utah.edu/common/home/saarman-group1/uphlfiles/BOLD_Chordata_db/BOLDChordata"
OUT="sanger_bold-chordata.m8"

blastn -query "$INFILE" \
       -db "$DataBASE" \
       -out "$OUT" \
       -outfmt '6 qseqid sseqid pident length mismatch gapopen qstart qend sstart send evalue bitscore qlen slen qseq sseq' \
       -evalue 1e-5 \
       -perc_identity 90 \
       -word_size 6 \
       -max_target_seqs 1000000 \
       -task blastn \
       -soft_masking false \
       -dust no \
       -num_threads "$SLURM_NTASKS"

echo "Rows written: $(wc -l < "$OUT")"
echo "Reads with at least one hit: $(cut -f1 "$OUT" | sort -u | wc -l) of $(grep -c '>' "$INFILE")"
