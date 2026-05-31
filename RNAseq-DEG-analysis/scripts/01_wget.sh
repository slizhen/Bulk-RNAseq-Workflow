while read id
do
    url=$(curl -s "https://www.ebi.ac.uk/ena/portal/api/filereport?accession=${id}&result=read_run&fields=fastq_ftp&format=tsv" | tail -n 1 | cut -f2)
    url=${url/ftp:/https:}

    wget -c "$url"
done < accession_number.txt
