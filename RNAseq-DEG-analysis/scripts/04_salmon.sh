cd /mnt/e/coursera_data/practice

for file in fastp_out/*_clean.fastq.gz; do
    # get sample name（delete the path and the suffix of _clean.fastq.gz）
    sample=$(basename "$file" _clean.fastq.gz)
    
    echo ">>> Processing $sample"
    
    salmon quant -i ref_data/salmon_index \
                 -l A \
                 -r "$file" \
                 -o "quant/$sample" \
                 --validateMappings
    
    echo ">>> Finished $sample"
done

echo ">>> All samples processed!"
