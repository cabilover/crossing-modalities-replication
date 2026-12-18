# Reads two restricted input tables; writes model summaries in a fresh output directory.
Clev <- c("LED","Sound","Vibration"); Flev <- c("Voice","Button","Gesture")
ph <- c("p1","p2","p3")
prepare <- function(blocks,extra,study=TRUE){
 k <- c("participant","scenario"); pick <- function(d,n){stopifnot(!anyDuplicated(names(d)),all(n %in% names(d))); d[,n,drop=FALSE]}
 b <- pick(blocks,c(k,"block","calling","feedback","tct")); e <- pick(extra,c(k,ph))
 stopifnot(!anyNA(b),!anyNA(e),!anyDuplicated(b[k]),!anyDuplicated(e[k]),!anyDuplicated(b[c("participant","block")]),nrow(b)==nrow(e))
 d <- merge(b,e,by=k,sort=TRUE); stopifnot(nrow(d)==nrow(b))
 for (v in c("tct",ph)) stopifnot(is.numeric(d[[v]]),all(is.finite(d[[v]]) & d[[v]]>=0))
 stopifnot(all(abs(rowSums(d[ph])-d$tct)<=1e-4))
 for(v in k) {stopifnot(all(nzchar(trimws(as.character(d[[v]])))));d[[v]] <- factor(d[[v]])}
 d$calling <- factor(d$calling,Clev); d$feedback <- factor(d$feedback,Flev); d$block <- factor(d$block,3:5)
 stopifnot(!anyNA(d),all(table(d$participant,d$block)==1L),all(table(d$calling,d$feedback)>0))
 if(study) stopifnot(nrow(d)==144,nlevels(d$participant)==48,nlevels(d$scenario)==9)
 d$trial <- factor(seq_len(nrow(d))); d
}
long <- function(d,phases){ do.call(rbind,lapply(phases,function(v) transform(d,phase=factor(v,phases),seconds=d[[v]]))) }
rankq <- function(x) qr(x,tol=1e-7)$rank
rel <- function(delta,x) sqrt(sum(delta^2))/max(1,sqrt(sum(x^2)))
fit <- function(y,rhs,re,d,rem=FALSE){
 ff <- as.formula(paste("~",rhs)); X <- model.matrix(ff,d)
 m <- lme4::lmer(as.formula(paste(y,"~",rhs,"+",re)),data=d,REML=rem,na.action=na.fail,
    control=lme4::lmerControl(optimizer="bobyqa",optCtrl=list(maxfun=200000)))
 if(length(m@optinfo$warnings)) stop("optimizer warnings"); cv <- m@optinfo$conv; msg <- unlist(cv$lme4$messages); stopifnot(all(cv$opt==0),all(grepl("^boundary [(]singular[)]",msg)),rankq(X)==length(lme4::fixef(m)))
 list(m=m,X=X,ff=ff,rank=rankq(X),singular=lme4::isSingular(m,tol=1e-4),dropped=paste(setdiff(colnames(X),names(lme4::fixef(m))),collapse=";"))
}
lrt <- function(r,f,nom){
 stopifnot(identical(rownames(r$X),rownames(f$X)),rel(qr.resid(qr(f$X,tol=1e-7),r$X),r$X)<=1e-8)
 df <- f$rank-r$rank; a <- logLik(f$m); b <- logLik(r$m); chi <- as.numeric(2*(a-b)); stopifnot(df==attr(a,"df")-attr(b,"df"),df>=0,df<=nom,chi>= -1e-6)
 data.frame(n=nrow(f$X),nominal_df=nom,df=df,status=if(df==nom)"full" else if(df>0)"partial" else "not estimable",chi2=if(df)max(0,chi) else NA_real_,p=if(df)pchisq(max(0,chi),df,lower.tail=FALSE) else NA_real_,rank_reduced=r$rank,cols_reduced=ncol(r$X),rank_full=f$rank,cols_full=ncol(f$X),drop_reduced=r$dropped,drop_full=f$dropped,singular_reduced=r$singular,singular_full=f$singular)
}
contrast_D <- function(f,d,phase_diff=FALSE){
 g <- expand.grid(calling=factor(Clev,Clev),feedback=factor(Flev,Flev),phase=if(phase_diff)factor(ph[1:2],levels(d$phase)) else 1)
 g$block <- d$block[1]; g$scenario <- d$scenario[1]; Z <- model.matrix(f$ff,g); stopifnot(identical(colnames(Z),colnames(f$X)))
 w <- c(1,-1,0,-1,1,0,-1,1,0)/3; if(phase_diff) w <- c(-w,w)
 L <- drop(crossprod(w,Z)); q <- qr(t(f$X),tol=1e-7); stopifnot(q$rank==f$rank); err <- rel(qr.resid(q,L),L); ok <- err<=1e-8
 est <- se <- NA_real_; if(ok){b <- lme4::fixef(f$m); l <- L[names(b)]; est <- sum(l*b); se <- sqrt(drop(crossprod(l,as.matrix(vcov(f$m)) %*% l))); stopifnot(is.finite(est),is.finite(se))}
 data.frame(n=nrow(f$X),estimable=ok,projection_error=err,estimate_s=est,se_s=se,lower95_s=est-qnorm(.975)*se,upper95_s=est+qnorm(.975)*se,singular=f$singular,rank=f$rank,columns=ncol(f$X),dropped=f$dropped)
}

args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 2L || any(!nzchar(args)))
  stop("Usage: Rscript run.R INPUT_DIR NEW_OUTPUT_DIR")
input <- normalizePath(args[1], mustWork = TRUE)
if (!dir.exists(input)) stop("INPUT_DIR must be a directory")
parent <- normalizePath(dirname(args[2]), mustWork = TRUE)
leaf <- basename(args[2])
if (leaf %in% c("", ".", "..")) stop("Choose a new output directory")
output <- file.path(parent, leaf)
if (parent == input || startsWith(parent, paste0(input, "/")) || input == "/")
  stop("Output must be outside the input directory")
files <- file.path(input, c("analysis_144.csv", "review_extra_144.csv"))
if (!all(file_test("-f", files))) stop("Required input files are missing")
if (!dir.create(output, mode = "0700", showWarnings = FALSE))
  stop("Output must be a new directory under an existing parent")
setwd(output)
blocks <- read.csv(files[1]); extra <- read.csv(files[2]); d <- prepare(blocks,extra); RE <- "(1|participant) + (1|scenario)";pr <- paste(RE,"+ (1|trial)");tt<-cc<-vv<-list()
record <- function(id,h){v <- as.data.frame(lme4::VarCorr(h$m));vv[[id]] <<- cbind(id=id,singular=h$singular,v[,c("grp","vcov")]);return(h)}
for(ps in list(ph,ph[1:2])){z<-long(d,ps);k<-paste(ps,collapse="_");full<-"phase*calling*feedback + block";red<-"(phase+calling+feedback)^2 + block";r<-record(paste(k,"reduced ML"),fit("seconds",red,pr,z));f<-record(paste(k,"full ML"),fit("seconds",full,pr,z));tt[[k]]<-lrt(r,f,4*(length(ps)-1));if(length(ps)==3)cc[[k]]<-contrast_D(record(paste(k,"full REML"),fit("seconds",full,pr,z,TRUE)),z,TRUE)}
d$mc <- factor(ifelse(paste(d$calling, d$feedback) %in%
        c("LED Button","LED Gesture","Vibration Button","Vibration Gesture","Sound Voice"),
        "compatible","incompatible"), c("incompatible","compatible"))
for(k in c("random","fixed","participant")){re<-if(k=="random")RE else "(1|participant)";for(bl in c(FALSE,TRUE)){adj<-paste(if(k=="fixed")"+ scenario" else "",if(bl)"+ block" else "");id<-paste(k,bl); if(!bl){tt[[id]]<-lrt(fit("tct",paste("calling+feedback",adj),re,d),fit("tct",paste("calling*feedback",adj),re,d),4);cc[[id]]<-contrast_D(fit("tct",paste("calling*feedback",adj),re,d,TRUE),d)};h<-fit("tct",paste("calling+feedback+mc",adj),re,d,TRUE);u<-as.data.frame(summary(pairs(emmeans::emmeans(h$m,~mc,lmer.df="asymptotic")),infer=TRUE));stopifnot(nrow(u)==1,u$contrast=="incompatible - compatible",is.finite(u$estimate));write.table(data.frame(id=id,estimate=u$estimate,lo=u$asymp.LCL,hi=u$asymp.UCL,singular=h$singular),file="mc.tsv",row.names=FALSE,quote=FALSE,sep="\t",append=file.exists("mc.tsv"),col.names=!file.exists("mc.tsv"))}}
write.csv(do.call(rbind,tt),"tests.csv");write.csv(do.call(rbind,cc),"contrasts.csv");write.csv(do.call(rbind,vv),"variance.csv",row.names=FALSE);print(sessionInfo())
