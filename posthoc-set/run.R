# Usage: Rscript --vanilla posthoc-set/run.R [--check-paths] DATA.csv CELLS.csv OUTPUT_DIR PRIOR_INT PRIOR_COMP
# DATA columns: tct, calling, feedback, participant, scenario.
# CELLS columns: calling, feedback, printed_S10 (one row per combination, any order).
# OUTPUT_DIR must be an existing empty directory. Results are for local use only.
# PRIOR_INT and PRIOR_COMP are previously reported ML p-values for the two contrasts.
args <- commandArgs(trailingOnly=TRUE)
if (identical(args, "--help")) {
  cat("Usage: Rscript --vanilla posthoc-set/run.R [--check-paths] DATA.csv CELLS.csv OUTPUT_DIR PRIOR_INT PRIOR_COMP\n",
      "DATA: tct,calling,feedback,participant,scenario. CELLS: calling,feedback,printed_S10 (one row per pairing).\n",
      "OUTPUT_DIR must exist and be empty. Supply previously reported ML p-values for interaction, then incompatibility.\n",
      "--check-paths checks the arguments without reading data or fitting models.\n", sep="")
  quit(save="no", status=0L)
}
check_only <- length(args) > 0L && identical(args[[1L]], "--check-paths")
if (check_only) args <- args[-1L]
if (length(args) != 5L || any(!nzchar(args))) stop("Expected two input files, an empty output directory, and two reference p-values.", call.=FALSE)
if (!all(file_test("-f", args[1:2])) || any(file.access(args[1:2], 4L) != 0L)) stop("Input files must be readable regular files.", call.=FALSE)
inputs <- normalizePath(args[1:2], mustWork=TRUE)
if (anyDuplicated(inputs)) stop("Input paths must be distinct.", call.=FALSE)
if (!dir.exists(args[3L]) || file.access(args[3L], 4L) != 0L || file.access(args[3L], 2L) != 0L || file.access(args[3L], 1L) != 0L) stop("Output directory must be readable, writable and searchable.", call.=FALSE)
out_dir <- normalizePath(args[3L], mustWork=TRUE)
if (length(list.files(out_dir, all.files=TRUE, no..=TRUE))) stop("Output directory must be empty.", call.=FALSE)
prior <- suppressWarnings(as.numeric(args[4:5]))
if (any(!is.finite(prior) | prior < 0 | prior > 1)) stop("Reference p-values must be in [0,1].", call.=FALSE)
if (check_only) quit(save="no", status=0L)
options(contrasts=c("contr.treatment","contr.poly"),na.action="na.fail",warn=1)
library(lme4); library(pbkrtest)
out <- function(x,f) write.csv(x,file.path(out_dir,paste0(f,".csv")),row.names=FALSE,na="")
d <- read.csv(inputs[1L])[c("tct","calling","feedback","participant","scenario")]; cs <- c("LED","Sound","Vibration"); fs <- c("Voice","Button","Gesture")
code <- function(d){d$calling<-factor(d$calling,cs);d$feedback<-factor(d$feedback,fs);d$set<-factor((as.integer(d$calling)+as.integer(d$feedback)-2L)%%3,0:2);d$incompat<-as.integer((d$calling=="Sound")!=(d$feedback=="Voice"));d}
d<-code(d); d$participant<-factor(d$participant);d$scenario<-factor(d$scenario); cnt<-table(unique(d[c("participant","set")])$set); out(data.frame(set=names(cnt),people=as.integer(cnt),rows=as.integer(table(d$set))),"gate")
stopifnot(!anyNA(d),all(is.finite(d$tct)),length(unique(d$participant))==48,nrow(d)==144,identical(as.integer(sort(cnt)),15:17),all(table(d$participant)==3),!anyDuplicated(d[c("participant","calling","feedback")]),all(tapply(d$set,d$participant,function(x) length(unique(x)))==1))
r<-"+(1|participant)+(1|scenario)"; rhs<-c(add="calling+feedback",int="calling*feedback",comp="calling+feedback+incompat",set="calling+feedback+set",setc="calling+feedback+set+incompat",seti="calling*feedback+set"); mods<-list(); diag<-list()
for(n in names(rhs)) for(rem in (if(n %in% c("int","add","comp")) c(F,T) else F)){key<-paste0(n,if(rem)"R" else "M"); m<-lmer(as.formula(paste("tct~",rhs[n],r)),d,REML=rem);mods[[key]]<-m;v<-as.data.frame(VarCorr(m));diag[[key]]<-data.frame(fit=key,group=v$grp,variance=v$vcov,singular=isSingular(m),optimizer_code=m@optinfo$conv$opt,message=paste(m@optinfo$conv$lme4$messages,collapse="; "))};out(do.call(rbind,diag),"diagnostics")
lrt<-function(lg,sm){a<-anova(sm,lg);unlist(a[2,c("Chisq","Df","Pr(>Chisq)")],use.names=F)}
m<-mods$setcM;ci<-confint(m,parm="incompat",method="Wald");a<-lrt(mods$setiM,mods$setM); out(data.frame(beta=fixef(m)["incompat"],se=sqrt(vcov(m)["incompat","incompat"]),lower=ci[1],upper=ci[2],chi2=a[1],df=a[2],p=a[3],dropped=paste(names(attr(getME(mods$setiM,"X"),"col.dropped")),collapse=";")),"set_tests")
g<-code(expand.grid(feedback=fs,calling=cs))
cells <- read.csv(inputs[2L], stringsAsFactors=FALSE, check.names=FALSE)
needed <- c("calling", "feedback", "printed_S10")
stopifnot(!anyDuplicated(names(cells)), all(needed %in% names(cells)), nrow(cells)==nrow(g),
          all(cells$calling %in% cs), all(cells$feedback %in% fs), !anyDuplicated(cells[c("calling","feedback")]),
          is.numeric(cells$printed_S10), all(is.finite(cells$printed_S10)))
cell_key <- function(calling, feedback) paste(calling, feedback, sep=":")
idx <- match(cell_key(g$calling,g$feedback), cell_key(cells$calling,cells$feedback))
stopifnot(!anyNA(idx))
g$printed_S10 <- cells$printed_S10[idx]
g$full_REML<-predict(mods$intR,g,re.form=NA);g$raw<-mapply(function(c,f)mean(d$tct[d$calling==c & d$feedback==f]),g$calling,g$feedback);g$n<-mapply(function(c,f)sum(d$calling==c & d$feedback==f),g$calling,g$feedback)
decomp<-function(data,y,W,label,target=NA){wh<-function(x)as.matrix(W)%*%as.matrix(x); A<-wh(model.matrix(~calling+feedback,data));S<-wh(model.matrix(~calling+feedback+set,data));z<-wh(data$incompat);v<-qr.resid(qr(A),z);u<-qr.resid(qr(S),z);b<-v-u; Y<-wh(y);ss<-function(a)sum(a*a); slope<-function(a)sum(a*Y)/ss(a);total<-slope(v); mix<-ss(b)/ss(v)*slope(b)+ss(u)/ss(v)*slope(u);stopifnot(abs(total-mix)<1e-6,is.na(target)||abs(total-target)<1e-6);data.frame(source=label,between=slope(b),within=slope(u),weight_between=ss(b)/ss(v),weight_within=ss(u)/ss(v),total=total,reconstructed=mix,target=target)}
res<-list();for(k in c("printed_S10","full_REML","raw"))res[[k]]<-decomp(g,g[[k]],diag(9),k);res$raw_n<-decomp(g,g$raw,diag(sqrt(g$n)),"raw_cell_n");for(k in c("compM","compR")){m<-mods[[k]];Z<-getME(m,"Z")%*%getME(m,"Lambda");V<-as.matrix(tcrossprod(Z))+diag(nrow(d));W<-forwardsolve(t(chol(V)),diag(nrow(d)));res[[k]]<-decomp(d,d$tct,W,k,fixef(m)["incompat"])};out(do.call(rbind,res),"decomposition")
z<-resid(lm(incompat~calling+feedback,g));b<-ave(z,g$set);u<-z-b;g$w_between<-b/sum(b*b);g$w_within<-u/sum(u*u);g$w_total<-z/sum(z*z);g$w_four_five<-ifelse(g$incompat==1,1/4,-1/5);out(g,"cells_weights");out(data.frame(source=c("printed_S10","full_REML","raw","pooled_rows"),unadjusted=c(sapply(g[c("printed_S10","full_REML","raw")],function(x)sum(x*g$w_four_five)),mean(d$tct[d$incompat==1])-mean(d$tct[d$incompat==0]))),"unadjusted")
# Same null and draws for both model comparisons. Workers receive only pre-generated draws.
set.seed(1);sim<-simulate(mods$addM,nsim=1000); iter<-function(i){events<-list(); estimates<-list();for(k in c("addM","intM","compM")){ev<-character(); o<-withCallingHandlers(refit(mods[[k]],sim[[i]]),warning=function(w){ev<<-c(ev,paste0("warning: ",conditionMessage(w)));invokeRestart("muffleWarning")},message=function(w){ev<<-c(ev,paste0("message: ",conditionMessage(w)));invokeRestart("muffleMessage")});estimates[[k]]<-as.numeric(logLik(o));events[[k]]<-data.frame(draw=i,fit=k,singular=isSingular(o),code=o@optinfo$conv$opt,condition=paste(c(ev,o@optinfo$conv$lme4$messages),collapse=" | "))};list(events=do.call(rbind,events),lr=2*(unlist(estimates)[2:3]-estimates[[1]]))};boot<-parallel::mclapply(seq_along(sim),iter,mc.cores=4,mc.set.seed=FALSE);stopifnot(all(vapply(boot,is.list,logical(1))));ev<-do.call(rbind,lapply(boot,`[[`,"events"));out(ev,"PB_diagnostics");out(as.data.frame(table(ev$fit,ev$singular)),"PB_boundary_counts");refs<-do.call(rbind,lapply(boot,`[[`,"lr"));pr<-list();for(k in c("int","comp")){lg<-mods[[paste0(k,"M")]];a<-lrt(lg,mods$addM);kr<-KRmodcomp(mods[[paste0(k,"R")]],mods$addR)$stats;ref<-refs[,paste0(k,"M")];pb<-PBmodcomp(lg,mods$addM,ref=ref);p<-pb$test["PBtest","p.value"];orig<-if(k=="int")prior[1L] else prior[2L];pr[[k]]<-data.frame(test=k,chi2=a[1],df=a[2],ML_p=a[3],prior=orig,rounded_match=round(a[3],3)==orig,KR_F=kr$Fstat,KR_ndf=kr$ndf,KR_ddf=kr$ddf,KR_p=kr$p.value,PB_p=p,seed=1,draws=length(ref),positive=sum(ref>0),extreme=sum(ref>a[1]));stopifnot(length(ref)==1000,all(is.finite(ref)),abs(p-(1+sum(ref>a[1]))/(1+sum(ref>0)))<1e-10)};out(do.call(rbind,pr),"primary");stopifnot(nrow(ev)==3000,nrow(g)==9,length(pr)==2,all(is.finite(ci)),a[2]==1)
