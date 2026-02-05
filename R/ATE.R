
#' Title causal dose-response curve estimated by IPTW method
#'
#' @param data Data that include outcome, treatments and all of covariates
#' @param w balance weights
#' @param out names of outcome
#' @param trt.list names of treatments
#'
#' @return tt_ATE1 is a linear dose-response function estimated using IPTW method.
#' @export
#'
#' @examples
ATE_est = function(data,w,out,trt.list){
  fA<-data[,trt.list]
  fY<-data[,out]
  fw<-data[,w]
  dataset<- data.frame(fY,fA,fw)
  colnames(dataset)<-c(out,trt.list,w)
  design.b<-svydesign(ids= ~1, weights = ~fw,data= dataset)
  ATE.formula<-formula(paste(out,"~",paste(trt.list,collapse="+")))
  tt_ATE <-svyglm(ATE.formula,design = design.b) #,family = binomial()
  tt_ATE1<-list(Trt_coef=summary(tt_ATE)$coefficients)
  return(tt_ATE1)
}


