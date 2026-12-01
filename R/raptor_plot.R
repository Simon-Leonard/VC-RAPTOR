#' raptor_plot
#'
#' @param res Table from get_main_sequence output corresponding to nucleotide distribution at each position
#' @param freq_min Minimum frequency used in get_main_sequence and run_VCraptoR functions
#'
#' @return ggplot object
#' @export
#' @import ggplot2
#' @importFrom scales rescale
raptor_plot <- function(res,freq_min){

  ### Plot nucleotide abundancy & Max frequency ----
  # suppressPackageStartupMessages(require(ggplot2))
  # suppressPackageStartupMessages(require(scales))

  if(nrow(res)==1){
    res3=t(as.matrix(res[,c("A","T","C","G","N")]))
  }else{
    res3=res[,c("A","T","C","G","N")]
  }

  df=data.frame(x = 1:nrow(res), ab=apply(res, 1, sum), freq_max=(apply(res3, 1, function(x){max(x/sum(x)*100)})))
  freq_max_range=range(df$freq_max, na.rm = T)
  df$freq_max=rescale(df$freq_max, from=c(freq_min*100,100), to=range(df$ab))

  #Set colors when weak signal
  df$col="black"
  df$col[rowSums(res3)<50]="yellow"
  df$col[rowSums(res3)<20]="orange"
  df$col[rowSums(res3)<10]="red"
  df$col[rowSums(res3)<5]="darkred"

  p <- ggplot(df)+ geom_point(aes(y=ab, x=x), colour=df$col) + geom_line(aes(y=ab, x=x))
  p <- p + geom_point(aes(y=freq_max, x=x), colour="blue") +geom_line(aes(y=freq_max, x=x), colour="blue")
  p <- p + scale_y_continuous(name = "Nucleotide abundancy",
                              sec.axis = sec_axis(~., name = "Max nt percentage", breaks = rescale(seq(0,100,5), to=range(df$ab), from=c(freq_min*100,100)),
                                                  labels=function(x){round(rescale(x, to=c(freq_min*100,100), from=range(df$ab)), 3)}), n.breaks = 10)
  p <- p + geom_hline(yintercept = rescale(freq_min*100, to=range(df$ab), from=c(freq_min*100,100)), colour="blue", linetype="dashed")
  p <- p + theme_classic() + ylab("Nucleotide abundancy")+xlab("Position before word")
  p <- p + theme(axis.text.y.right = element_text(colour="blue"), axis.title.y.right = element_text(colour="blue"), axis.line.y.right = element_line(colour="blue"))
  p <- p + scale_x_reverse()

  return(p)
}
