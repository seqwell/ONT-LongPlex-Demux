process NANOFILT {
  
  input:
    tuple val(pair_id),  path(fq) 

  output:
    tuple  val(pair_id), path('*.fastq.gz') 
    
     script:
     """
     gunzip -c $fq | NanoFilt -q 9   | gzip > ${pair_id}.filtered.fastq.gz
     """
  
  
}