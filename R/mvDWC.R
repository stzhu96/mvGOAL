
#' Title multivariate dual-weigt correlation (mvDWC) for selecting optimal lambda
#'
#' @param DataM DataM Data that include outcome, treatments and all of covariates
#' @param varlist varlist names of potential confounders including known and unknown
#' @param trt.var names of treatments
#' @param wgt balancing weights
#' @param beta the GCC statistics that quantify the conditional correlation between covariates and the outcome
#'
#' @return wAMD is a vector of multivariate dual-weight correlation.
#' @export
#'
#' @examples
wAMD_function <- function(DataM,varlist,trt.var,wgt,beta){
  diff_vec <- matrix(NA,nrow=length(varlist),ncol=length(trt.var))
  rownames(diff_vec) <- varlist
  D<-as.matrix(DataM[,trt.var])
  X<-as.matrix(DataM[,varlist])
  for (i in 1:length(trt.var)) {
    for(jj in 1:length(varlist)){
      diff_vec[jj,i]<-abs(weightedCorr(D[,i],X[,jj], method="Pearson",DataM[,wgt]))
    }
  }
  wdiff_vec = rowSums(diff_vec) * abs(beta)
  wAMD = c(sum(wdiff_vec))
  ret = list( diff_vec = diff_vec, wdiff_vec = wdiff_vec, wAMD = wAMD )
  return(ret)
}
