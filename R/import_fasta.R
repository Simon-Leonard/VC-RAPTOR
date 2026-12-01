#' import_fasta
#'
#' @param fasta fasta file name
#' @param reverse_complement One of R1,R2,no,all to select reads to reverse complement. R1 argument (respectively R2) will reverse complement reads with names ending by "/1" (respectively "/2")
#'
#' @return a read_freq object : Two column matrix containing read sequence (first column) and corresponding amount (column 2)
#' @export
#' @importFrom utils read.csv
#' @importFrom spgs reverseComplement
#' @examples
#' #read_freq=import_fasta(fasta="path/to/my/fasta/file/my_fasta.fa", reverse_complement="R1")
import_fasta=function(fasta, reverse_complement=c("no","R1","R2","all")){
  # Function to
  # import fasta with read.csv
  # reverse complement nothing or R1 reads or R2 reads or both

  # suppressPackageStartupMessages(require(spgs))

  reverse_complement=match.arg(reverse_complement)

  fasta=read.csv(fasta, header=F, stringsAsFactors = F)

  if(reverse_complement!="no"){
    print("Reverse complementing sequences")
    if(reverse_complement=="all"){
      ind=grep("^>", fasta[,1])+1
    }else if(reverse_complement=="R1"){
      ind=grep("/1$", fasta[,1])+1
    }else if(reverse_complement=="R2"){
      ind=grep("/2$", fasta[,1])+1
    }
    fasta[ind,1]=reverseComplement(fasta[ind,1], case="upper")
  }

  # return(fasta)

  print("Aggregating reads")
  # Keep read sequences only (delete name lines)
  reads=fasta[!grepl(">",fasta$V1),]

  # Agregate identical reads
  read_pops=data.frame(table(reads))
  colnames(read_pops)=c("read","freq")

  return(read_pops)

}
