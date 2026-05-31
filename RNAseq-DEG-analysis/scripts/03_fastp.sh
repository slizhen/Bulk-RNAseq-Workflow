
cd /mnt/e/coursera_data/practice
mkdir -p fastp_out


for file in data/*.fastq.gz; do
    base=$(basename "$file" .fastq.gz)
    fastp -i "$file" -o "fastp_out/${base}_clean.fastq.gz"
done
