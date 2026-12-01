#' distrib_upstream_nt
#'
#' @param read_freq output from import_fasta function; Two column matrix containing read sequence (first column) and corresponding amount (column 2)
#' @param word nt sequence
#'
#' @return 1 line dta frame containing number of each nt (A,T,C,G,N) at the upstream position of the input word in the input reads. E means "end of read" and corresponds to read containing the word without upstream nt
#' @export
#'
#' @examples
#' read_freq=data.frame(read=c("ACTG","ATGC","TGAC","TCCC"), freq=c(1,2,1,2))
#' distrib_upstream_nt(read_freq, word="TG")
distrib_upstream_nt=function(read_freq, word){
  # From a read_freq object (output from import_fasta function) and a word
  # Select reads containing the word
  # Return the abundance of each nucleotide before word

  word=toupper(word)

  # Get sequences containing the input word
  read_word=read_freq[grepl(word, read_freq$read),]

  # Safeguard : word is not found in fasta
  if(nrow(read_word)==0){
    warning("The input word is not found in input fasta file")
    distrib=c("A"=0,"T"=0,"C"=0,"G"=0,"N"=0, "E"=0)
    return(distrib)
  }

  # Get word start position in each read
  word_pos=gregexpr(word, read_word$read)

  # How many the word is found in each read
  rep_word=do.call(c,lapply(word_pos, length))

  # Safeguard : word present multiple times in a read -> delete read
  if (any(rep_word!=1)) {
    warning(paste("Found", sum(rep_word!=1), "reads with multiple occurences of the word, deleting these reads"))

    read_word=read_word[rep_word==1,]

    # Safeguard : no more reads in fasta_word
    if(nrow(read_word)==0){
      warning("The input word is only found in reads with multiple occurences")
      distrib=c("A"=0,"T"=0,"C"=0,"G"=0,"N"=0, "E"=0)
      return(distrib)
    }

  }

  # Final word start position in each read
  word_pos=as.numeric(gregexpr(word, read_word$read))

  #Get reads with nt upstream the word
  no_upstream_nt=sum(word_pos==1)
  sum_no_upstream_nt=sum(read_word$freq[word_pos==1])
  read_word=read_word[word_pos!=1,]
  word_pos=word_pos[word_pos!=1]

  # Get upstream nt
  upstream_nt=substring(read_word$read, word_pos-1, word_pos-1)

  #Ponderate upstream nt according to freq
  upstream_nt=rep(upstream_nt, times=read_word$freq)

  # Get abundance of each nucleotide upstream the word
  distrib=sapply(c("A","T","C","G","N"), function(x){sum(x == upstream_nt)})
  distrib["E"]=sum_no_upstream_nt

  return(distrib)
}
