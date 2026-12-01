#!/bin/bash
#SBATCH -J mor_blast_chunk
#SBATCH -p kshctest02
#SBATCH -N 1
#SBATCH -n 1
#SBATCH -c 8
#SBATCH --mem=8G
#SBATCH -t 08:00:00
#SBATCH -o chunk_%j.out
#SBATCH -e chunk_%j.err
set -euo pipefail
module load apps/python/3.8.13 apps/blast/2.10.0
hostname
python3 --version
blastn -version
exec python3 -u mor_blast_resume.py ../phase4d_retry_blast
