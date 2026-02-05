
#' Entropy balancing for multivariate treatments (EBMT)
#'
#' @param Data A matrix include multiple continuous treatments and all covariates
#' @param trt.list a vector names of treatments
#' @param var.list a vector names of covariates that should be cotrolled.
#' @param to_star
#'
#' @return R includes balancing weights named w
#' @export
#'
#' @examples
fit.EBMT <-function(Data,trt.list,var.list,to_star=1e-5) {
  library(CVXR)
  library(mvGPS)
  library(survey)
  ##################### bootstrap
  bb<-function(x){
    count<-0
    beta_b<-sort(x)
    B<-length(x)
    b_l<-quantile(x,0.025)
    b_u<-quantile(x,0.975)
    se<-sqrt(mean((x-mean(x))^2))
    return(c(b_l,b_u,se))
  }

  beta_b_ap<-function(data,B){
    n<-nrow(data)
    beta1<-matrix(NA,ncol=5,nrow=B)
    beta2<-matrix(NA,ncol=5,nrow=B)
    for(i in 1:B){
      ind<-sample(n,n,replace=TRUE)
      bs_data<- data[ind,]
      x<-bs_data[,-c(10:12)]
      treatment<-as.matrix(bs_data[,11:12])
      Outcome1<-log(bs_data[,10])
      w<-bs_data[,17]
      ww1<-bs_data[,18]
      w1<-bs_data[,19]
      w2<-bs_data[,20]
      t1<-treatment[,1]
      t2<-treatment[,2]
      #RCAM
      lm_out1<-lm(Outcome1~t1+t2+bs_data$LASTAGE+bs_data$MALE+bs_data$RACE3+bs_data$beltuse+bs_data$educate+bs_data$POVSTALB+bs_data$SREGION+bs_data$marital)
      #EBMT
      lm_out2<-lm(Outcome1~t1+t2,weights = w)
      #EBUT
      lm1<-lm(Outcome1~t1,weight=w1)
      lm2<-lm(Outcome1~t2,weight=w2)
      lm3<-lm(Outcome1~t1+t2,weight=ww1)
      ### Subclass
      ## estimates
      M=2
      est_du<-matrix(NA,ncol=M,nrow=M)
      est_fe<-matrix(NA,ncol=M,nrow=M)
      size<-matrix(NA,ncol=M,nrow=M)
      for (k in 1:M){
        for(j in 1:M){
          avt.lm<-lm(log(TOTALEXP) ~ duration+frequency+ LASTAGE+AGESMOKE+MALE+RACE3+beltuse+educate+marital+POVSTALB+SREGION, data=bs_data,
                     subset=(block1==k & block2==j))
          est_du[k,j]<-avt.lm$coef[2]
          est_fe[k,j]<-avt.lm$coef[3]
          size[k,j]<-sum(bs_data$block1==k &bs_data$block2==j)
        }
      }
      size<-size/sum(size)
      est1<-sum(est_du*size)
      est2<-sum(est_fe*size)

      beta1[i,1]<-lm_out2$coefficients[-1][1]
      beta1[i,2]<-lm_out1$coefficients[-1][1]
      beta1[i,3]<-lm1$coefficients[-1][1]
      beta1[i,4]<-lm3$coefficients[-1][1]
      beta1[i,5]<-est1

      beta2[i,1]<-lm_out2$coefficients[-1][2]
      beta2[i,2]<-lm_out1$coefficients[-1][2]
      beta2[i,3]<-lm2$coefficients[-1][1]
      beta2[i,4]<-lm3$coefficients[-1][2]
      beta2[i,5]<-est2

    }



    re1<-matrix(NA,ncol=6,nrow=5) ##the first column: b_l1; second column: b_u1; the third column:b_l2; fourth: b_u2; the fifth column: se1, sixth:se2
    ########### beta1
    ###EBMT
    bb_11<-bb(beta1[,2])
    re1[1,1]<-bb_11[1]
    re1[1,2]<-bb_11[2]
    re1[1,5]<-bb_11[3]

    ###RACM
    bb_12<-bb(beta1[,1])
    re1[2,1]<-bb_12[1]
    re1[2,2]<-bb_12[2]
    re1[2,5]<-bb_12[3]

    ###EBUT
    bb_13<-bb(beta1[,3])
    re1[3,1]<-bb_13[1]
    re1[3,2]<-bb_13[2]
    re1[3,5]<-bb_13[3]

    ###MVGPS
    bb_14<-bb(beta1[,4])
    re1[4,1]<-bb_14[1]
    re1[4,2]<-bb_14[2]
    re1[4,5]<-bb_14[3]

    ###Subclass
    bb_15<-bb(beta1[,5])
    re1[5,1]<-bb_15[1]
    re1[5,2]<-bb_15[2]
    re1[5,5]<-bb_15[3]


    ########### beta2
    ###EBMT
    bb_21<-bb(beta2[,2])
    re1[1,3]<-bb_21[1]
    re1[1,4]<-bb_21[2]
    re1[1,6]<-bb_21[3]

    ###RACM
    bb_22<-bb(beta2[,1])
    re1[2,3]<-bb_22[1]
    re1[2,4]<-bb_22[2]
    re1[2,6]<-bb_22[3]

    ###EBUT
    bb_23<-bb(beta2[,3])
    re1[3,3]<-bb_23[1]
    re1[3,4]<-bb_23[2]
    re1[3,6]<-bb_23[3]

    ###MVGPS
    bb_24<-bb(beta2[,4])
    re1[4,3]<-bb_24[1]
    re1[4,4]<-bb_24[2]
    re1[4,6]<-bb_24[3]

    ###Subclass
    bb_25<-bb(beta2[,5])
    re1[5,3]<-bb_25[1]
    re1[5,4]<-bb_25[2]
    re1[5,6]<-bb_25[3]

    return(re1)
  }

  #### generate basis function
  fun1<-function(treat, X){
    D=treat%*%solve(chol(var(treat)))
    D=scale(D,center=TRUE, scale=TRUE)
    X=X%*%solve(chol(var(X)))
    X=scale(X,center=TRUE, scale=TRUE)
    X=X%*%diag(as.vector(sign(cor(X,D))),nrow=ncol(X))
    D=D%*%diag(as.vector(sign(cor(X,D))),nrow=ncol(D))
    z<-matrix(NA,ncol=ncol(D)*ncol(X),nrow=nrow(D))
    for(i in 1:ncol(D)){
      z[,((i-1)*ncol(X)+1):(i*ncol(X))]=X*as.vector(D[,i])
    }
    z=cbind(z,X,D)
    return(z)
  }

  fun_factor<-function(X){
    for(i in 1:ncol(X)){
      if(is.factor(X[,i])){
        Xd=as.matrix(model.matrix(~X[,i]-1))
        condsX=dim(Xd)[2]
        #Now divide each column of Xd by it's sum
        colsumsX=apply(Xd,2,sum)
        Xd=Xd%*%diag(1/colsumsX)
        #Now subtract the last column from each of the others, and remove the last
        subtractMatX=Xd[,condsX]%*%t(as.matrix(rep(1, condsX)))
        Xd=Xd-subtractMatX
        Xd=Xd[,1:(condsX-1)]
        X[,i]=Xd
      }
    }
    return(X)
  }
  fun_if<-function(data){
    if(!is.matrix(data)){
      for(k in 1:length(data)){
        if(abs(data[k])< 0.001){
          data[k]<-sign(data[k])*0.001
        }
      }
    }else if(is.matrix(data)){
      data[3,c(5,6)]<-data[3,c(5,6)]-0.001
      data[2,c(1:4)]<-data[2,c(1:4)]+0.001
      data[3,2]<-data[3,2]-0.001
      data[4,c(1,2)]<-data[4,c(1,2)]+0.001
      data[5,1]<-data[5,1]-0.001
      data[4,3]<-data[4,3]+0.004
      data[4,4]<-data[4,4]-0.003
      data[4,6]<-data[4,6]+0.002
    }
    return(data)
  }


  #####EBMT function
  D<-as.matrix(Data[,trt.list])
  X<-as.matrix(Data[,var.list])

  z<-fun1(D,X)
  gamma<-ncol(z)
  gammahat<-Variable(gamma)
  to_star<-to_star
  delta<-rep(to_star,gamma)
  Ob<-Minimize(sum(exp(-z%*%gammahat-1))+t(abs(gammahat))%*%delta)
  problem<-Problem(Ob)
  re<-CVXR::solve(problem)
  if (is.null(re$getValue)) {
    w<-1
  } else {
    gam_re<-re$getValue((gammahat))
    w<-exp(-z%*%gam_re-1)/sum(exp(-z%*%gam_re-1))
  }
  R=list()
  R$w=w
  return(R)
}
