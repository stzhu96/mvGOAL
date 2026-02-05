

#' Title  multivariate generalized outcome-adaptive LASSO estimation with conditional correlation quantified by the Ball correlation (mvGOAL-ball)
#'
#' @param data Data that include outcome, treatments and all of covariates
#' @param var.list names of potential unknown confounders
#' @param covar names of known confounders
#' @param Trt names of treatments
#' @param out names of outcome
#' @param lambda_vec a vector of possible lambda values and defualt is c(-10,-5,-2,-1.5,-1.25,-1,-0.75, -0.5, -0.25, 0.25, 0.49,0.6,0.8,1,1.5,2)
#' @param gamma_convergence the value of gamma converagence and defualt is 2
#'
#' @return ATE is the linear dose-response function estimated using IPTW method.    selectedVar is covariates that mvGOAL-linear selected. Ideally, it include confounders and prognostic covariates.    lambda is the optimal lambda corresponding to minimized mvDWC.    bweight is the IPTW weights corresponding to the optimal lambda.    wAMD_vec is a vector of mvDWC for each lambda.
#' @export
#'
#' @examples
mtGOAL_ball<-function (data,var.list,covar=NULL,Trt=trt.list,out="Y",lambda_vec=c(-10,-5,-2,-1.5,-1.25,-1,-0.75, -0.5, -0.25, 0.25, 0.49,0.6,0.8,1,1.5,2),gamma_convergence=2) {
  Data<-data
  n<-dim(Data)[1]
  #??׼??
  temp.mean <- colMeans(Data[,var.list])
  Temp.mean <- matrix(temp.mean,ncol=length(var.list),nrow=nrow(Data),byrow=TRUE)
  Data[,var.list] <- Data[,var.list] - Temp.mean
  temp.sd <- apply(Data[var.list],FUN=sd,MARGIN=2)
  Temp.sd <- matrix(temp.sd,ncol=length(var.list),nrow=nrow(Data),byrow=TRUE)
  Data[var.list] <- Data[,var.list] / Temp.sd
  rm(list=c("temp.mean","Temp.mean","temp.sd","Temp.sd"))
  #outcome model
  if (is.null(covar)) {
    allvar<-var.list
  } else {
    allvar<-c(covar,var.list)
  }

  betaXY1 <- rep(NA,length(allvar))
  names(betaXY1)<-allvar
  for (j in allvar) {
    Xj<-allvar[-which(allvar==j)]
    y.form <- formula(paste(out,"~",paste(c(trt.list,Xj),collapse="+")))
    lm.Y <- glm(y.form,data=Data) #,family = binomial()
    R.Y<-lm.Y$residuals
    Xj.form <- formula(paste(j,"~",paste(Xj,collapse="+")))
    lm.Xj <- lm(Xj.form,data=Data)
    R.Xj<-lm.Xj$residuals
    #Rij<-R.Y*R.Xj
    #betaXY1[j]<-mean(Rij,na.rm=T)/sqrt(mean(Rij^2,na.rm=T)+(mean(Rij,na.rm=T))^2)
	betaXY1[j]<-abs(bcor(matrix(R.Y), matrix(R.Xj),distance=FALSE))
  }


  betaXY1<- betaXY1/ max(betaXY1)
  betaXY<-betaXY1[var.list]
  lambda_vec <- lambda_vec
  names(lambda_vec) <- as.character(lambda_vec)
  gamma_convergence_factor <- gamma_convergence
  gamma_vals <- 2*( gamma_convergence_factor - lambda_vec + 1 )
  names(gamma_vals) <- names(lambda_vec)

  wAMD_vec=rep(NA, length(lambda_vec))
  ATE_lambda=vector(mode = "list", length(lambda_vec))
  names(ATE_lambda)=names(wAMD_vec)=names(lambda_vec)
  coeff_XA <- vector(mode = "list", length(lambda_vec))
  names(coeff_XA) = names(lambda_vec)
  EBMT.var<-list()
  bweights<-matrix(NA,ncol=length(lambda_vec),nrow=n)
  colnames(bweights)<-names(lambda_vec)

  for(lil in names(lambda_vec)){
    il = lambda_vec[lil]
    ig = gamma_vals[lil]
    if (is.null(covar)) {
      logit_oal <- glmnet(x=as.matrix(Data[,var.list]), y=as.matrix(Data[,trt.list]), penalty.factor=abs(betaXY)^(-ig),
                          family="mgaussian",lambda=n^(il))

      XA<-matrix(NA,ncol=1,nrow=length(var.list))
      rownames(XA)<-var.list
      colnames(XA)<-"temp_NA"
      for (m in trt.list) {
        XA_mat<-as(logit_oal$beta[[m]],"Matrix")
        XA<-cbind(XA,XA_mat)
      }
      XA<-XA[,-which(colnames(XA)=="temp_NA")]
      colnames(XA)<-trt.list
      coeff_XA[[lil]] <- XA

      EBMT.var[[lil]]<-unique(rownames(which(round(coeff_XA[[lil]][var.list,],5)!=0,arr.ind = T)))
      if (length(EBMT.var[[lil]])!=0) {
        EBMT_fit<-fit.EBMT (Data=Data,trt.list=trt.list,var.list=EBMT.var[[lil]],to_star=1e-5)
        Data[,paste("w",lil,sep="")]<-EBMT_fit$w
      } else {
        Data[,paste("w",lil,sep="")]<-1
      }
      wAMD_vec[lil] <- wAMD_function(DataM=Data,varlist=var.list,trt.var=trt.list,
                                     wgt=paste("w",lil,sep=""),beta=betaXY[var.list])$wAMD
      ATE_lambda[[lil]] <- ATE_est(data=Data,w=paste("w",lil,sep=""),out=out,trt.list=trt.list)

    } else{
      logit_oal <- glmnet(x=as.matrix(Data[,allvar]), y=as.matrix(Data[,trt.list]), penalty.factor=c(rep(0,length(covar)),abs(betaXY)^(-ig)),
                          family="mgaussian",lambda=n^(il))


      XA<-matrix(NA,ncol=1,nrow=length(var.list))
      rownames(XA)<-var.list
      colnames(XA)<-"temp_NA"
      for (m in trt.list) {
        XA_mat<-as(logit_oal$beta[[m]],"Matrix")
        XA_mat<-XA_mat[var.list,]
        XA<-cbind(XA,XA_mat)
      }
      XA<-XA[,-which(colnames(XA)=="temp_NA")]
      colnames(XA)<-trt.list
      coeff_XA[[lil]] <- XA

      EBMT.var[[lil]]<-c(covar,unique(rownames(which(round(coeff_XA[[lil]][var.list,],5)!=0,arr.ind = T))))
      if (length(EBMT.var[[lil]])!=0) {
        EBMT_fit<-fit.EBMT (Data=Data,trt.list=trt.list,var.list=EBMT.var[[lil]],to_star=1e-5)
        Data[,paste("w",lil,sep="")]<-EBMT_fit$w
      } else {
        Data[,paste("w",lil,sep="")]<-1
      }
      wAMD_vec[lil] <- wAMD_function(DataM=Data,varlist=allvar,trt.var=trt.list,
                                     wgt=paste("w",lil,sep=""),beta=betaXY1[allvar])$wAMD
      ATE_lambda[[lil]] <- ATE_est(data=Data,w=paste("w",lil,sep=""),out=out,trt.list=trt.list)

    }
    bweights[,lil]<-Data[,paste("w",lil,sep="")]
  }
  ATE<-ATE_lambda[[which.min(wAMD_vec)]]
  Svar<-EBMT.var[[which.min(wAMD_vec)]]
  lambda<-names(wAMD_vec)[which.min(wAMD_vec)]
  w_lil<-names(wAMD_vec)[which.min(wAMD_vec)]
  fw<-Data[,paste("w",w_lil,sep="")]
  GOAL_results<-list(
    ATE=ATE,
    selectedVar=Svar,
    lambda=lambda,
    bweight=fw,
    wAMD_vec=wAMD_vec
  )
  return (GOAL_results)
}
