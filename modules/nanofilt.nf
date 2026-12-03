process NANOFILT {
  
  input:
    tuple val(pair_id),  path(fq) 

  output:
    tuple  val(pair_id), path('*.fastq.gz') 
    
     script:
     """
     gunzip -c $fq | NanoFilt -q ${params.min_qscore}   | gzip > ${pair_id}.filtered.fastq.gz
     """
  
  
}