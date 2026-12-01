#' run_VCRaptor
#'
#' @param fasta_file fasta file name
#' @param reverse_complement One of R1,R2,no,all to select reads to reverse complement. R1 argument (respectively R2) will reverse complement reads with names ending by "/1" (respectively "/2")
#' @param words charachter vector containing nt sequences to use as input seeds
#' @param window Sliding window size (step=1)
#' @param freq_min Minimum frequency to add the main nucleotide in the main sequence. Otherwise, N is kept.
#' @param max_length Main sequence max length (the algorithm stops when max_length is reached)
#' @param output_dir Directory to print the outputs (1 fasta file containing the main sequence, 1 png file containing the raptor plot et 1 rds file containing the main sequence and the nucleotide distribution at each position of the main sequence)
run_VCRaptor=function(fasta_file, reverse_complement=c("no","R1","R2","all"), words, window=38, freq_min=0.51, max_length=500, output_dir=getwd()){

  ### Import fasta ----
  print("Importing fasta")
  read_freq=import_fasta(fasta_file, reverse_complement = reverse_complement)


  for (word in words){

    print(paste("Using ", word, "as original seed", sep=""))
    final_output=list()

    ### Get abundances ----
    print("Computing abundances")
    res=get_main_sequence(read_freq, word, window, freq_min, max_length=max_length)
    final_output$res_table=res$table
    final_output$seq_maj=res$seq_maj
    res=res$table


    print("Exporting outputs")
    sample_name=substring(fasta_file, max(as.numeric(gregexpr("/",fasta_file)[[1]]))+1, max(as.numeric(gregexpr("\\.",fasta_file)[[1]]))-1)

    if(sum(res)=="0"){
      print("No exporting plots because no signal")
    }else{
      p=raptor_plot(res, freq_min=freq_min)
      ggsave(filename = paste(output_dir,"/",sample_name,"_",word,".png", sep=""), device = "png", plot = p, height = 7, width = 7)
    }

    out_fasta=data.frame(v1=c(paste(">",sample_name,"_",word, sep=""),final_output$seq_maj))
    write.table(out_fasta, file=paste(output_dir,"/",sample_name,"_",word,".fa", sep=""), row.names=F, col.names = F, quote = F, sep="\t")
    saveRDS(final_output, paste(output_dir,"/",sample_name,"_",word,".rds", sep=""))

  }

  print("Done")

}
