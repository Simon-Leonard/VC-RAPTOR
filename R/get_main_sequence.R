#' Get main sequence
#'
#' @param read_freq output from import_fasta function; Two column matrix containing read sequence (first column) and corresponding amount (column 2)
#' @param word nt sequence
#' @param window Sliding window size (step=1)
#' @param freq_min Minimum frequency to add the main nucleotide in the main sequence. Otherwise, N is kept.
#' @param max_length Main sequence max length (the algorithm stops when max_length is reached)
#'
#' @return A list containing : 1) The retained main sequence 2) Nucleotide distribution at each position of the corresponding sequence
get_main_sequence=function(read_freq, word, window=38, freq_min= 0.51, max_length=500){

  ### Safeguard parameters
  # 1>=freq_min>0.5
  # window>0 & integer

  if(!is.numeric(window)){stop("Window has to be numeric")}
  if(!is.numeric(freq_min)){stop("freq_min has to be numeric")}
  if(!is.numeric(max_length)){stop("freq_min has to be numeric")}

  if(any(c(window,freq_min,max_length<0))){"window, freq_min and max_length have to be positive"}

  word=toupper(word)

  while_condition =TRUE # parameter used for the while loop
  output_distrib_table=matrix(data=NA, nrow=0, ncol=6 , dimnames = list(c(),c("A","T","C","G","N","E")))
  seq_maj=word

  while (while_condition) {
    print(nchar(seq_maj))

    #Reducing next word according to window parameter
    if (window!=0) {
      if (window <= nchar(seq_maj)){
        word=substring(seq_maj, 1, window)
      }else{
        word=seq_maj
      }
    } else {
      word=seq_maj
    }

    # Replace N by [A|T|G|C|N]
    # word=gsub("N", "\\[A\\|T\\|G\\|C\\|N]", word)
    
    word=stri_replace_all_regex(word, 
                                pattern=c("R","Y","S","W",
                                          "K","M",
                                          "B","D","H","V",
                                          "N"), 
                                replacement=c("\\[A\\|G]","\\[C\\|T]","\\[C\\|G]","\\[A\\|T]",
                                              "\\[G\\|T]","\\[C\\|A]",
                                              "\\[C\\|T\\|G]","\\[A\\|T\\|G]","\\[C\\|T\\|A]","\\[C\\|A\\|G]",
                                              "\\[A\\|T\\|G\\|C\\|N]"), 
                                vectorize=F)

    # Get n-1 abundance of each nt
    distrib=distrib_upstream_nt(read_freq, word)

    #Test 1 : Do we have total abundance > 0
    read_sum=sum(distrib[c("A","T","C","G","N")])

    if (read_sum !=0){

      #Test 2 : Do we have max freq > freq_min
      freq_max=max(distrib[c("A","T","C","G","N")])/read_sum

      if (freq_max > freq_min){

        #Adding most frequent nt to most freq sequence ( = word object)
        nt_to_add=names(distrib[c("A","T","C","G","N")])[distrib[c("A","T","C","G","N")] ==
                                                           max(distrib[c("A","T","C","G","N")])]
        seq_maj=paste(nt_to_add, seq_maj, sep="")


      }else{
        seq_maj=paste("N", seq_maj, sep="")

        # while_condition=FALSE
        # print("Stopping loop because freq_max < freq_min")
      }
    }else{
      while_condition=FALSE
      print("Stopping loop because no reads")
    }


    # Add abundances to output_distrib_table
    output_distrib_table=rbind(output_distrib_table, distrib)

    if(nchar(seq_maj)>=max_length){
      print("Stopping loop because reaching to max length")
      while_condition=FALSE
    }



  }

  rownames(output_distrib_table)=1:nrow(output_distrib_table)
  print(paste("Most frequent sequence :", seq_maj, sep=" "))
  # return(output_distrib_table)
  return(list(table=output_distrib_table, seq_maj=seq_maj))

}
