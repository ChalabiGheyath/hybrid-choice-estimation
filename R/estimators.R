# Functions for the one-factor hybrid choice model: likelihoods, derivatives, optimisers, standard errors.
#
# Parameter vector (71):
#   1-55   observed utility coefficients
#   56     attitude coefficient (WFH utility only)
#   57-59  log loadings
#   60-71  for each indicator, first threshold then 3 log gaps
#
# Alternatives are always in the order PT, WFH, car driver, other commuting.
# fit_plugin, fit_i2s and fit_joint at the bottom are the functions to call. The scripts pass e = globalenv(),
# which is where they look up everything else in this file.

P56 <- 56L

# log(exp(a) - exp(b)), needs a >= b
logdiff <- function(a,b) {
 stopifnot(all(a>=b))
 a+log(-expm1(b-a))
}

# Second derivatives of -log P(indicator = y) at each node, for the loading and 4 threshold parameters of one item
analytic_ordinal_node_curvature <- function(y,lambda,raw,z) {
 stopifnot(length(y)==1L,y%in%1:5,length(lambda)==1L,is.finite(lambda),
  lambda>0,length(raw)==4L,all(is.finite(raw)),length(z)>=1L,all(is.finite(z)))
 Q<-length(z);gap<-c(0,exp(raw[2:4]))
 tau<-raw[1L]+c(0,cumsum(gap[2:4]))
 stopifnot(all(is.finite(gap)),all(is.finite(tau)),all(diff(tau)>0))
 # v and h are the first and (diagonal) second derivatives of tau[k]-lambda*z.
 # For the outer categories the boundary is infinite, so set them to 0, otherwise we get 0*Inf.
 boundary<-function(k) {
  v<-h<-matrix(0,Q,5L)
  if(k==0L || k==5L)return(list(b=rep(if(k==0L)-Inf else Inf,Q),v=v,h=h))
  v[,1L]<-h[,1L]<--lambda*z;v[,2L]<-1
  if(k>=2L)for(r in 2:k)v[,r+1L]<-h[,r+1L]<-gap[r]
  list(b=tau[k]-lambda*z,v=v,h=h)
 }
 lo<-boundary(y-1L);hi<-boundary(y)
 li<-log_interval(lo$b,hi$b)
 flo<-exp(dnorm(lo$b,log=TRUE)-li)
 fhi<-exp(dnorm(hi$b,log=TRUE)-li)
 stopifnot(all(is.finite(li)),all(is.finite(flo)),all(is.finite(fhi)))
 score<-hi$v*fhi-lo$v*flo
 blo<-ifelse(is.finite(lo$b),lo$b,0)
 bhi<-ifelse(is.finite(hi$b),hi$b,0)
 H<-array(0,c(Q,5L,5L))
 for(a in 1:5)for(b in a:5) {
  # P = Phi(hi)-Phi(lo)
  h<-score[,a]*score[,b]+fhi*bhi*hi$v[,a]*hi$v[,b]-
   flo*blo*lo$v[,a]*lo$v[,b]
  if(a==b)h<-h-fhi*hi$h[,a]+flo*lo$h[,a]
  H[,a,b]<-h;H[,b,a]<-h
 }
 stopifnot(all(is.finite(H)))
 H
}

# log(Phi(hi) - Phi(lo)), using the upper tail when lo > 0 to keep precision
log_interval <- function(lo,hi) {
 stopifnot(length(lo)==length(hi),all(lo<hi))
 out<-numeric(length(lo));right<-lo>0
 out[right]<-logdiff(pnorm(lo[right],lower.tail=FALSE,log.p=TRUE),
                     pnorm(hi[right],lower.tail=FALSE,log.p=TRUE))
 out[!right]<-logdiff(pnorm(hi[!right],log.p=TRUE),pnorm(lo[!right],log.p=TRUE))
 out
}

logsumexp <- function(x) {
 m<-max(x);if(!is.finite(m))return(m)
 m+log(sum(exp(x-m)))
}

# Log-likelihood and score with the attitude integrated out.
# theta_fixed = NULL gives the joint model; with theta_fixed the measurement part is held (two-step).
extended_comparison_objective <- function(Y,design,nodes=161L,theta_fixed=NULL) {
 B<-as.integer(dim(design$X)[3L])

 prepared<-comparison_prepare_measurement(Y,nodes);G<-nrow(prepared$Y)
 extended_comparison_validate_design(design,G,require_choice=TRUE)
 cc<-extended_comparison_choice_cache(design);cl<-cc$cluster;D<-cc$D
 choice<-as.integer(design$choice);joint<-is.null(theta_fixed)
 if(!joint)stopifnot(length(theta_fixed)==15L,all(is.finite(theta_fixed)))
 fixed_theta<-theta_fixed
 stat<-c(fn_calls=0,gr_calls=0,score_calls=0,he_calls=0,evaluations=0,
  measurement_evaluations=0,measurement_cache_hits=0,evaluation_cpu_seconds=0)
 last<-value<-last_theta<-last_measurement<-NULL
 get_measurement<-function(theta) {
  if(!is.null(last_theta)&&identical(last_theta,theta)) {
   stat['measurement_cache_hits']<<-stat['measurement_cache_hits']+1
   return(last_measurement)
  }
  mm<-comparison_measurement_prepared(prepared,theta)
  stat['measurement_evaluations']<<-stat['measurement_evaluations']+1
  last_theta<<-theta;last_measurement<<-mm;mm
 }
 if(!joint)get_measurement(fixed_theta)
 calc<-function(par) {
  stopifnot(length(par)==if(joint)(B+16L) else (B+1L),all(is.finite(par)))
  if(!is.null(last)&&identical(last,par))return(value)
  begin<-sum(proc.time()[1:2]);stat['evaluations']<<-stat['evaluations']+1
  psi<-par[1:(B+1L)];theta<-if(joint)par[(B+2L):(B+16L)] else fixed_theta
  mm<-get_measurement(theta);z<-mm$nodes
  cn<-extended_comparison_choice_nodes(cc,psi,z)
  chosen<-cn$base[cbind(seq_len(D),choice)]
  # sum over the workdays of each person first, then integrate (the attitude is the same on all days)
  day_log<-chosen-cn$logden+outer(as.numeric(choice==2L),psi[(B+1L)]*z)
  panel_log<-rowsum(day_log,cl,reorder=TRUE)
  lw<-mm$log_weights+panel_log
  conditional_ll<-apply(lw,1L,logsumexp)
  weights<-exp(lw-conditional_ll)
  stopifnot(all(is.finite(conditional_ll)),all(is.finite(weights)),
   max(abs(rowSums(weights)-1))<1e-10)
  day_weights<-weights[cl,,drop=FALSE]
  pbar<-matrix(vapply(cn$prob,function(pp)rowSums(pp*day_weights),numeric(D)),
   nrow=D,ncol=4L)
  expected<-Reduce('+',lapply(1:4,function(a)cc$X[[a]]*pbar[,a]))
  observed<-Reduce('+',lapply(1:4,function(a)cc$X[[a]]*as.numeric(choice==a)))
  psi_score<-rowsum(observed-expected,cl,reorder=TRUE)
  ez<-drop(weights%*%z)
  epz<-rowSums(sweep(cn$prob[[2L]]*day_weights,2L,z,'*'))
  alpha_score<-rowsum(matrix(as.numeric(choice==2L)*ez[cl]-epz,ncol=1L),cl,reorder=TRUE)
  psi_score<-cbind(psi_score,alpha_score)
  if(joint) {
   ts<-matrix(vapply(1:15,function(j)rowSums(weights*
    matrix(mm$node_scores[,,j],nrow=mm$unique_patterns)[mm$pattern_index,,drop=FALSE]),numeric(G)),
    nrow=G,ncol=15L)
   score<-cbind(psi_score,ts);person_ll<-conditional_ll+mm$marginal_ll
  } else {
   score<-psi_score;person_ll<-conditional_ll
  }
  stopifnot(all(is.finite(score)),all(is.finite(person_ll)))
  value<<-list(fn=-sum(person_ll),gr=-colSums(score),score=score,
   loglik=person_ll,measurement=mm)
  last<<-par
  stat['evaluation_cpu_seconds']<<-stat['evaluation_cpu_seconds']+sum(proc.time()[1:2])-begin
  value
 }
 fn<-function(p){stat['fn_calls']<<-stat['fn_calls']+1;calc(p)$fn}
 gr<-function(p){stat['gr_calls']<<-stat['gr_calls']+1;calc(p)$gr}
 score<-function(p){stat['score_calls']<<-stat['score_calls']+1;calc(p)$score}
 he<-function(p) {
  # numerical version, replaced by the analytic one in extended_analytic_comparison_objective
  stat['he_calls']<<-stat['he_calls']+1
  H<-optimHess(p,fn,gr);(H+t(H))/2
 }
 list(fn=fn,gr=gr,score=score,he=he,
  loglik=function(p)calc(p)$loglik,measurement=function(p)calc(p)$measurement,
  counters=function()as.list(stat),parameters=if(joint)(B+16L) else (B+1L),
  method=if(joint)'B-J shared kernel' else 'S-I shared kernel',
  hessian_type='numerical Hessian of analytic gradient; evaluation cost included')
}

# Choice probabilities for each workday at each value z of the attitude
extended_comparison_choice_nodes <- function(cached,psi,z) {
 B<-as.integer(ncol(cached$X[[1L]]))

 stopifnot(length(psi)==(B+1L),all(is.finite(psi)))
 D<-cached$D;Q<-length(z)
 base<-vapply(cached$X,function(x)drop(x%*%psi[1:B]),numeric(D))
 base<-matrix(base,nrow=D,ncol=4L)
 uw<-outer(base[,2L],psi[(B+1L)]*z,'+')
 stopifnot(all(is.finite(base)),all(is.finite(uw)))
 mx<-pmax(uw,base[,1L],base[,3L],base[,4L])
 ee<-list(exp(base[,1L]-mx),exp(uw-mx),exp(base[,3L]-mx),exp(base[,4L]-mx))
 den<-Reduce('+',ee);logden<-mx+log(den)
 list(prob=lapply(ee,function(x)x/den),logden=logden,base=base,wfh_utility=uw)
}

extended_comparison_choice_cache <- function(design) {
 B<-as.integer(dim(design$X)[3L])

 D<-dim(design$X)[1L]
 list(X=lapply(1:4,function(a)matrix(design$X[,a,],nrow=D,ncol=B)),
  cluster=design$cluster,G=design$people,D=D)
}

# Design with the posterior mean of the attitude as an extra WFH variable
plugin_arrays <- function(design,means){
 stopifnot(length(means)==design$people,all(is.finite(means)))
 X<-lapply(1:4,function(a)cbind(design$X[,a,],alpha=if(a==2)means[design$cluster] else rep(0,length(design$cluster))))
 X
}

# Log-likelihood, score, posterior mean and variance for one response pattern
measurement_pattern <- function(y,theta,q){
 p<-measurement_unpack(theta);z<-q$nodes;Q<-length(z)
 lp<-rep(0,Q);S<-matrix(0,Q,15)
 for(j in 1:3){
  k<-y[j];tt<-c(-Inf,p$tau[,j],Inf)
  lo<-tt[k]-p$lambda[j]*z;hi<-tt[k+1]-p$lambda[j]*z
  li<-log_interval(lo,hi);lp<-lp+li
  flo<-exp(dnorm(lo,log=TRUE)-li);fhi<-exp(dnorm(hi,log=TRUE)-li)
  S[,j]<-p$lambda[j]*z*(flo-fhi)
  dt<-matrix(0,Q,4)
  if(k<=4)dt[,k]<-fhi
  if(k>=2)dt[,k-1]<-dt[,k-1]-flo
  ix<-3+(j-1)*4+1:4
  S[,ix[1]]<-rowSums(dt)
  for(r in 2:4)S[,ix[r]]<-rowSums(dt[,r:4,drop=FALSE])*exp(p$raw[r,j])
 }
 lw<-log(q$weights)+lp;ll<-logsumexp(lw);w<-exp(lw-ll)
 m<-sum(w*z);v<-sum(w*(z-m)^2)
 stopifnot(is.finite(ll),all(is.finite(S)),abs(sum(w)-1)<1e-10,v>=0)
 list(ll=ll,score=drop(w%*%S),mean=m,variance=v,weights=w)
}

# Gauss-Hermite nodes and weights for a standard normal (Golub-Welsch)
normal_quadrature <- function(n) {
 stopifnot(n>=3,n==as.integer(n))
 J<-matrix(0,n,n);J[cbind(1:(n-1),2:n)]<-sqrt(1:(n-1));J<-J+t(J)
 e<-eigen(J,symmetric=TRUE);ix<-order(e$values)
 list(nodes=e$values[ix],weights=e$vectors[1,ix]^2)
}

analytic_weighted_score_covariance <- function(score,weights) {
 stopifnot(is.matrix(score),nrow(score)==length(weights),
  all(is.finite(score)),all(is.finite(weights)),all(weights>=0),
  abs(sum(weights)-1)<1e-8)
 # centre first, more accurate when the posterior is narrow
 centered<-sweep(score,2L,drop(weights%*%score),'-')
 crossprod(centered*sqrt(weights))
}

analytic_complete_measurement_hessian <- function(prepared,theta,weights) {
 p<-measurement_unpack(theta);Y<-prepared$Y;z<-prepared$quad$nodes
 G<-nrow(Y);Q<-length(z)
 stopifnot(is.matrix(weights),identical(dim(weights),c(G,Q)),
  all(is.finite(weights)),all(weights>=0),max(abs(rowSums(weights)-1))<1e-8)
 H<-matrix(0,15L,15L)
 # Loop over item and category instead of people, the full array would be too big for memory
 for(j in 1:3) {
  ix<-c(j,3L+(j-1L)*4L+1:4)
  for(y in sort(unique(Y[,j]))) {
   w<-colSums(weights[Y[,j]==y,,drop=FALSE])
   block<-analytic_ordinal_node_curvature(y,p$lambda[j],p$raw[,j],z)
   H[ix,ix]<-H[ix,ix]+matrix(drop(w%*%matrix(block,nrow=Q)),5L,5L)
  }
 }
 stopifnot(all(is.finite(H)))
 (H+t(H))/2
}

# Same as measurement_pattern but for all patterns, also keeps the scores at each node.
# Only the distinct patterns are computed (125 at most) and then matched back to people.
comparison_measurement_prepared <- function(prepared,theta) {
 p<-measurement_unpack(theta);z<-prepared$quad$nodes
 lprior<-log(prepared$quad$weights);Q<-length(z)
 patterns<-prepared$patterns;K<-nrow(patterns);ix<-prepared$pattern_index
 logpost<-matrix(0,K,Q);score_nodes<-array(0,c(K,Q,15L))
 marginal<-means<-variances<-numeric(K);marginal_score<-matrix(0,K,15L)
 for(i in seq_len(K)) {
  lp<-numeric(Q);S<-matrix(0,Q,15L)
  for(j in 1:3) {
   k<-patterns[i,j];tt<-c(-Inf,p$tau[,j],Inf)
   lo<-tt[k]-p$lambda[j]*z;hi<-tt[k+1L]-p$lambda[j]*z
   li<-log_interval(lo,hi);lp<-lp+li
   flo<-exp(dnorm(lo,log=TRUE)-li);fhi<-exp(dnorm(hi,log=TRUE)-li)
   S[,j]<-p$lambda[j]*z*(flo-fhi)
   dt<-matrix(0,Q,4L)
   if(k<=4L)dt[,k]<-fhi
   if(k>=2L)dt[,k-1L]<-dt[,k-1L]-flo
   pos<-3L+(j-1L)*4L+1:4
   S[,pos[1L]]<-rowSums(dt)
   for(r in 2:4)S[,pos[r]]<-rowSums(dt[,r:4,drop=FALSE])*exp(p$raw[r,j])
  }
  lw<-lprior+lp;ll<-logsumexp(lw);logw<-lw-ll;w<-exp(logw)
  stopifnot(is.finite(ll),all(is.finite(S)),!anyNA(logw),
   max(logw)<=1e-10,abs(sum(w)-1)<1e-10)
  marginal[i]<-ll;logpost[i,]<-logw;score_nodes[i,,]<-S
  means[i]<-sum(w*z);variances[i]<-sum(w*(z-means[i])^2)
  marginal_score[i,]<-drop(w%*%S)
 }
 list(nodes=z,log_weights=logpost[ix,,drop=FALSE],means=means[ix],
  variances=variances[ix],marginal_ll=marginal[ix],
  marginal_score=marginal_score[ix,,drop=FALSE],
  pattern_index=ix,node_scores=score_nodes,unique_patterns=K)
}

comparison_prepare_measurement <- function(Y,nodes) {
 Y<-as.matrix(Y)
 stopifnot(ncol(Y)==3L,nrow(Y)>=1L,all(is.finite(Y)),all(Y%in%1:5),
  length(nodes)==1L,is.finite(nodes),nodes>=3L,nodes==as.integer(nodes))
 key<-apply(Y,1L,paste,collapse=':');keys<-unique(key)
 list(Y=Y,pattern_index=match(key,keys),
  patterns=Y[match(keys,key),,drop=FALSE],quad=normal_quadrature(nodes))
}

# Second stage of the plug-in: ordinary MNL with the posterior mean as a regressor
plugin_objective <- function(design,means){
 X<-plugin_arrays(design,means);y<-design$choice;G<-design$people
 last<-NULL;value<-NULL
 calc<-function(psi){
  if(!is.null(last)&&identical(last,psi))return(value)
  u<-sapply(X,function(x)drop(x%*%psi));mx<-apply(u,1,max)
  e<-exp(u-mx);p<-e/rowSums(e)
  ex<-Reduce('+',lapply(1:4,function(a)X[[a]]*p[,a]))
  chosen<-Reduce('+',lapply(1:4,function(a)X[[a]]*as.numeric(y==a)))
  score<-rowsum(chosen-ex,design$cluster,reorder=TRUE)
  value<<-list(fn=sum(mx+log(rowSums(e))-u[cbind(seq_along(y),y)]),
   gr=colSums(ex-chosen),score=score,
   he=Reduce('+',lapply(1:4,function(a)crossprod(X[[a]],X[[a]]*p[,a])))-crossprod(ex))
  last<<-psi;value
 }
 list(fn=function(p)calc(p)$fn,gr=function(p)calc(p)$gr,he=function(p)calc(p)$he,score=function(p)calc(p)$score)
}

# Adds the analytic Hessian to extended_comparison_objective (Section S4)
extended_analytic_comparison_objective <- function(Y,design,nodes=161L,theta_fixed=NULL) {
 B<-as.integer(dim(design$X)[3L])

 reference<-extended_comparison_objective(Y,design,nodes,theta_fixed)
 prepared<-comparison_prepare_measurement(Y,nodes)
 G<-nrow(prepared$Y);Q<-length(prepared$quad$nodes)
 extended_comparison_validate_design(design,G,require_choice=TRUE)
 cc<-extended_comparison_choice_cache(design);D<-cc$D;cl<-cc$cluster
 choice<-as.integer(design$choice);joint<-is.null(theta_fixed)
 P<-if(joint)(B+16L) else (B+1L)
 day_rows<-split(seq_len(D),factor(cl,levels=seq_len(G)))
 observed<-Reduce('+',lapply(1:4,function(a)cc$X[[a]]*as.numeric(choice==a)))
 observed_panel<-rowsum(observed,cl,reorder=TRUE)
 observed_wfh<-drop(rowsum(matrix(as.numeric(choice==2L),D,1L),cl,reorder=TRUE))
 stat<-c(he_calls=0,analytic_hessian_evaluations=0,
  analytic_hessian_cache_hits=0,analytic_hessian_cpu_seconds=0)
 last<-value<-NULL
 he<-function(par) {
  stat['he_calls']<<-stat['he_calls']+1
  stopifnot(length(par)==P,all(is.finite(par)))
  if(!is.null(last)&&identical(last,par)) {
   stat['analytic_hessian_cache_hits']<<-stat['analytic_hessian_cache_hits']+1
   return(value)
  }
  begin<-sum(proc.time()[1:2])
  on.exit({stat['analytic_hessian_cpu_seconds']<<-
   stat['analytic_hessian_cpu_seconds']+sum(proc.time()[1:2])-begin},add=TRUE)
  stat['analytic_hessian_evaluations']<<-stat['analytic_hessian_evaluations']+1
  psi<-par[1:(B+1L)];theta<-if(joint)par[(B+2L):(B+16L)] else theta_fixed
  mm<-reference$measurement(par);z<-mm$nodes
  cn<-extended_comparison_choice_nodes(cc,psi,z)
  chosen<-cn$base[cbind(seq_len(D),choice)]
  day_log<-chosen-cn$logden+outer(as.numeric(choice==2L),psi[(B+1L)]*z)
  panel_log<-rowsum(day_log,cl,reorder=TRUE)
  lw<-mm$log_weights+panel_log
  ll<-apply(lw,1L,logsumexp)
  weights<-exp(lw-ll)
  stopifnot(all(is.finite(weights)),max(abs(rowSums(weights)-1))<1e-10)
  wd<-weights[cl,,drop=FALSE]
  prob<-cn$prob;H<-matrix(0,P,P)
  # Part 1: MNL Hessian averaged over the posterior.
  # Average the probabilities over the nodes before the matrix products, much faster than node by node.
  hb<-matrix(0,B,B)
  for(a in 1:4) {
   ep<-rowSums(prob[[a]]*wd)
   hb<-hb+crossprod(cc$X[[a]],cc$X[[a]]*ep)
   for(b in a:4) {
    epab<-rowSums(prob[[a]]*prob[[b]]*wd)
    block<-crossprod(cc$X[[a]],cc$X[[b]]*epab)
    hb<-hb-if(a==b)block else block+t(block)
   }
  }
  H[1:B,1:B]<-hb
  zw<-sweep(wd,2L,z,'*')
  beta_alpha<-drop(crossprod(cc$X[[2L]],rowSums(prob[[2L]]*zw)))
  for(a in 1:4)beta_alpha<-beta_alpha-
   drop(crossprod(cc$X[[a]],rowSums(prob[[2L]]*prob[[a]]*zw)))
  H[1:B,(B+1L)]<-beta_alpha;H[(B+1L),1:B]<-beta_alpha
  H[(B+1L),(B+1L)]<-sum(sweep(prob[[2L]]*(1-prob[[2L]])*wd,2L,z^2,'*'))
  if(joint)H[(B+2L):(B+16L),(B+2L):(B+16L)]<-
   analytic_complete_measurement_hessian(prepared,theta,weights)
  # Part 2: subtract the posterior covariance of the score, person by person (Louis, 1982).
  # The choice-measurement block of the Hessian comes only from this part.
  for(i in seq_len(G)) {
   dd<-day_rows[[i]]
   expected<-Reduce('+',lapply(1:4,function(a)
    crossprod(prob[[a]][dd,,drop=FALSE],cc$X[[a]][dd,,drop=FALSE])))
   bs<-matrix(observed_panel[i,],Q,B,byrow=TRUE)-expected
   as<-z*(observed_wfh[i]-colSums(prob[[2L]][dd,,drop=FALSE]))
   ss<-cbind(bs,as)
   if(joint)ss<-cbind(ss,matrix(mm$node_scores[mm$pattern_index[i],,,drop=FALSE],Q,15L))
   H<-H-analytic_weighted_score_covariance(ss,weights[i,])
  }
  H<-(H+t(H))/2
  stopifnot(all(is.finite(H)),identical(dim(H),c(P,P)))
  last<<-par;value<<-H;H
 }
 reference_counters<-reference$counters
 counters<-function() {
  ref<-reference_counters()
  ref$reference_he_calls<-ref$he_calls
  for(n in names(stat))ref[[n]]<-unname(stat[n])
  ref$analytic_hessian_cpu_includes_reference_cache_miss<-TRUE
  ref
 }
 reference$he<-he;reference$counters<-counters
 reference$reference_counters<-reference_counters
 reference$method<-if(joint)'B-J shared kernel, exact analytic Hessian' else
  'S-I shared kernel, exact analytic Hessian'
 reference$hessian_type<-'exact analytic observed Hessian of fixed-quadrature objective'
 reference
}

extended_comparison_validate_design <- function(design,G,require_choice=TRUE) {
 B<-as.integer(dim(design$X)[3L])

 stopifnot(is.list(design),length(dim(design$X))==3L,
  identical(as.integer(dim(design$X)[2:3]),c(4L,B)),
  all(is.finite(design$X)),length(design$people)==1L,design$people==G)
 D<-dim(design$X)[1L];cl<-design$cluster
 stopifnot(D>=G,length(cl)==D,all(is.finite(cl)),all(cl==as.integer(cl)),
  setequal(cl,seq_len(G)))
 if(require_choice)stopifnot(length(design$choice)==D,all(design$choice%in%1:4))
 invisible(TRUE)
}

expanded_plugin_predict <- function(design,means,psi){
   extended_comparison_validate_design(design,design$people,FALSE)
   B<-dim(design$X)[3];stopifnot(length(psi)==B+1L,all(is.finite(psi)),
     length(means)==design$people,all(is.finite(means)))
   X<-plugin_arrays(design,means)
   u<-sapply(X,function(x)drop(x%*%psi));u<-u-apply(u,1,max)
   p<-exp(u);p/rowSums(p)
  }

comparison_measurement <- function(Y,theta,nodes=161L) {
 comparison_measurement_prepared(comparison_prepare_measurement(Y,nodes),theta)
}

measurement_unpack <- function(theta){
 stopifnot(length(theta)==15,all(is.finite(theta)))
 raw<-matrix(theta[4:15],4,3);lambda<-exp(theta[1:3])
 tau<-apply(raw,2,function(x)c(x[1],x[1]+cumsum(exp(x[2:4]))))
 stopifnot(all(is.finite(lambda)),all(lambda>0),all(is.finite(tau)),
  all(apply(tau,2,function(x)all(diff(x)>0))))
 list(lambda=lambda,tau=tau,raw=raw)
}

measurement_pack <- function(lambda,tau){
 stopifnot(all(lambda>0),all(apply(tau,2,function(x)all(diff(x)>0))))
 c(log(lambda),as.vector(apply(tau,2,function(x)c(x[1],log(diff(x))))))
}

# Clustered sandwich for stacked estimating equations. Used for all three estimators.
stacked_sandwich <- function(scores, A, correction = TRUE) {
  scores <- as.matrix(scores); A <- as.matrix(A)
  G <- nrow(scores); P <- ncol(scores)
  stopifnot(G > 1L, P > 0L, identical(dim(A), c(P, P)),
            all(is.finite(scores)), all(is.finite(A)),
            is.logical(correction), length(correction) == 1L,
            !is.na(correction))
  # A is not symmetric for the two-step estimators (stage 2 depends on stage 1 but not the reverse), so don't symmetrise it
  B <- crossprod(scores)
  influence <- t(solve(A, t(scores)))
  factor <- if (correction) G / (G - 1) else 1
  V <- crossprod(influence) * factor
  V <- (V + t(V)) / 2
  sv <- svd(A, nu = 0, nv = 0)$d
  eig <- eigen(V, symmetric = TRUE, only.values = TRUE)$values
  list(status = 'COMPUTED', vcov = V, influence = influence,
       A = A, B = B, scores = scores,
       diagnostics = list(people = G, parameters = P,
         correction_factor = factor, A_condition = max(sv) / min(sv),
         A_smallest_singular_value = min(sv),
         A_asymmetry = max(abs(A - t(A))),
         covariance_min_eigenvalue = min(eig),
         finite_covariance = all(is.finite(V)),
         influence_convention = paste('Each row is A^{-1} s_i with A the',
           'sum negative Jacobian; V = correction * crossprod(influence).'),
         score_centering = 'None: empirical sum of raw estimating-score outer products.'))
}

# Central differences
inference_numeric_jacobian <- function(fun, par, step = 1e-5) {
  stopifnot(is.numeric(par), all(is.finite(par)), length(step) == 1L,
            is.finite(step), step > 0)
  base <- as.numeric(fun(par))
  ans <- vapply(seq_along(par), function(j) {
    delta <- numeric(length(par)); delta[j] <- step
    (as.numeric(fun(par + delta)) - as.numeric(fun(par - delta))) / (2 * step)
  }, numeric(length(base)))
  stopifnot(all(is.finite(ans)))
  matrix(ans, nrow = length(base), ncol = length(par))
}

# Newton with the exact Hessian and step halving. A small ridge is tried if the Hessian is not positive definite.
expanded_polish <- function (f, p, max_updates = 6L) 
{
    trace <- list()
    status <- "BUDGET_EXHAUSTED"
    for (k in 0:max_updates) {
        g <- f$gr(p)
        H <- f$he(p)
        H <- (H + t(H))/2
        stopifnot(all(is.finite(c(p, g, H))))
        ev <- eigen(H, symmetric = TRUE, only.values = TRUE)$values
        if (min(ev) > 1e-08 && max(ev)/min(ev) < 1e+10 && max(abs(g)) < 
            1e-07) {
            status <- "TARGET_MET"
            break
        }
        if (k == max_updates) 
            break
        accepted <- FALSE
        before <- f$fn(p)
        scale <- max(1, max(abs(diag(H))))
        for (ridge in c(0, 1e-10, 1e-08, 1e-06, 1e-04, 0.01, 
            1)) {
            Hr <- H + diag(ridge * scale, length(p))
            if (min(eigen(Hr, symmetric = TRUE, only.values = TRUE)$values) <= 
                1e-08) 
                next
            step <- solve(Hr, g)
            descent <- sum(g * step)
            if (!is.finite(descent) || descent <= 0) 
                next
            for (j in 0:19) {
                q <- p - step * 2^(-j)
                v <- tryCatch(f$fn(q), error = function(e) Inf)
                if (is.finite(v) && v <= before - 1e-04 * 2^(-j) * 
                  descent + 1e-10) {
                  p <- q
                  accepted <- TRUE
                  trace[[length(trace) + 1L]] <- list(ridge = ridge, 
                    fraction = 2^(-j), objective = v)
                  break
                }
            }
            if (accepted) 
                break
        }
        if (!accepted) {
            status <- "STEP_FAILED"
            break
        }
    }
    list(par = p, status = status, updates = length(trace), trace = trace)
}

# Quasi-Newton (nlminb)
expanded_optimize <- function (f, start, iterations = 1000L, evaluations = 3000L, 
    tolerance = 1e-12) 
{
    nlminb(start, f$fn, gradient = f$gr, control = list(iter.max = iterations, 
        eval.max = evaluations, rel.tol = tolerance, x.tol = 1e-10))
}

# First stage: measurement model only
measurement_objective <- function(Y,nodes=81){
 Y<-as.matrix(Y);stopifnot(ncol(Y)==3,nrow(Y)>1,all(Y%in%1:5))
 keys<-apply(Y,1,paste,collapse=':');unique_keys<-unique(keys)
 ix<-match(keys,unique_keys);patterns<-Y[match(unique_keys,keys),,drop=FALSE]
 counts<-tabulate(ix,nbins=nrow(patterns));q<-normal_quadrature(nodes)
 last<-NULL;value<-NULL
 calc<-function(theta){
  if(!is.null(last)&&identical(last,theta))return(value)
  ans<-lapply(seq_len(nrow(patterns)),function(i)measurement_pattern(patterns[i,],theta,q))
  ss<-do.call(rbind,lapply(ans,function(r)r$score))
  value<<-list(fn=-sum(counts*vapply(ans,function(r)r$ll,numeric(1))),
   gr=-drop(counts%*%ss),scores=ss[ix,,drop=FALSE],
   mean=vapply(ans,function(r)r$mean,numeric(1))[ix],
   variance=vapply(ans,function(r)r$variance,numeric(1))[ix])
  last<<-theta;value
 }
 list(fn=function(p)calc(p)$fn,gr=function(p)calc(p)$gr,
 score=function(p)calc(p)$scores,posterior=function(p)calc(p)[c('mean','variance')],
 patterns=nrow(patterns))
}

analytic_measurement_objective <- function(Y,nodes=161L) {
 reference<-measurement_objective(Y,nodes)
 prepared<-comparison_prepare_measurement(Y,nodes)
 G<-nrow(prepared$Y);Q<-length(prepared$quad$nodes)
 counts<-tabulate(prepared$pattern_index,nbins=nrow(prepared$patterns))
 pattern_rows<-match(seq_along(counts),prepared$pattern_index)
 stat<-c(he_calls=0,analytic_hessian_evaluations=0,
  analytic_hessian_cache_hits=0,analytic_hessian_cpu_seconds=0)
 last<-value<-NULL
 he<-function(theta) {
  stat['he_calls']<<-stat['he_calls']+1
  stopifnot(length(theta)==15L,all(is.finite(theta)))
  if(!is.null(last)&&identical(last,theta)) {
   stat['analytic_hessian_cache_hits']<<-stat['analytic_hessian_cache_hits']+1
   return(value)
  }
  begin<-sum(proc.time()[1:2])
  on.exit({stat['analytic_hessian_cpu_seconds']<<-
   stat['analytic_hessian_cpu_seconds']+sum(proc.time()[1:2])-begin},add=TRUE)
  stat['analytic_hessian_evaluations']<<-stat['analytic_hessian_evaluations']+1
  mm<-comparison_measurement_prepared(prepared,theta)
  weights<-exp(mm$log_weights)
  H<-analytic_complete_measurement_hessian(prepared,theta,weights)
  for(k in seq_along(counts)) {
   ss<-matrix(mm$node_scores[k,,,drop=FALSE],Q,15L)
   H<-H-counts[k]*analytic_weighted_score_covariance(ss,weights[pattern_rows[k],])
  }
  H<-(H+t(H))/2
  stopifnot(all(is.finite(H)),identical(dim(H),c(15L,15L)))
  last<<-theta;value<<-H;H
 }
 reference$he<-he
 reference$counters<-function()as.list(stat)
 reference$reference_counters<-function()list(available=FALSE,
  reason='measurement_objective has no counters; fn/gr/score/posterior are unchanged.')
 reference$hessian_type<-'exact analytic observed Hessian of measurement fixed-quadrature objective'
 reference
}

# Second stage given theta. SP = plug-in, SI = integrated
expanded_stage2 <- function(Y,design,theta,method=c('SP','SI'),nodes=161L){
   method<-match.arg(method);extended_comparison_validate_design(design,nrow(Y))
   stopifnot(length(theta)==15L)
   if(method=='SI')return(extended_analytic_comparison_objective(Y,design,nodes,theta_fixed=theta))
   means<-comparison_measurement(Y,theta,nodes)$means
   base<-plugin_objective(design,means);B<-dim(design$X)[3]
   guard<-function(fun)function(p){stopifnot(length(p)==B+1L,all(is.finite(p)));fun(p)}
   list(fn=guard(base$fn),gr=guard(base$gr),he=guard(base$he),score=guard(base$score),
        predict=function(p)expanded_plugin_predict(design,means,p))
  }

expanded_joint <- function(Y,design,nodes=161L){
   extended_comparison_validate_design(design,nrow(Y))
   extended_analytic_comparison_objective(Y,design,nodes)
  }

# Trust-region step from the eigen decomposition (More and Sorensen, 1983)
generic_tr_subproblem <- function(values, vectors, g, Delta) {
  a <- drop(crossprod(vectors, g)); gnorm <- sqrt(sum(g^2))
  step_at <- function(lambda) -drop(vectors %*% (a / (values + lambda)))
  size <- function(s) sqrt(sum(s^2))
  lowest <- min(values)
  if (lowest > 0) {
    s <- step_at(0)
    if (size(s) <= Delta) return(list(step = s, boundary = FALSE, hard_case = FALSE))
  }
  floor_lambda <- max(0, -lowest)
  if (lowest <= 0) {
    flat <- abs(values - lowest) <= 1e-10 * max(1, abs(lowest))
    if (all(abs(a[flat]) <= 1e-10 * max(1, gnorm))) {
      b <- ifelse(flat, 0, a / (values - lowest)); s0 <- -drop(vectors %*% b)
      if (size(s0) <= Delta) {
        tau <- sqrt(Delta^2 - sum(s0^2))
        return(list(step = s0 + tau * vectors[, which(flat)[1]], boundary = TRUE, hard_case = TRUE))
      }
    }
  }
  lo <- floor_lambda + 1e-14 * max(1, floor_lambda); hi <- floor_lambda + gnorm / Delta + 1
  for (i in seq_len(200L)) {
    mid <- (lo + hi) / 2
    if (size(step_at(mid)) > Delta) lo <- mid else hi <- mid
  }
  list(step = step_at(hi), boundary = TRUE, hard_case = FALSE)
}

# Probability, posterior weights, mean and variance for all 125 response patterns
pattern_table <- function(e, theta, nodes) {
  Y <- as.matrix(expand.grid(1:5, 1:5, 1:5)); m <- e$comparison_measurement(Y, theta, nodes)
  list(p = exp(m$marginal_ll), W = exp(m$log_weights), z = m$nodes, mean = m$means, var = m$variances)
}

vcov_i2s <- function(e, x, p) {
  theta <- p[P56 + 1:15]; f1 <- e$measurement_objective(x$Y, 321L); f2 <- e$expanded_joint(x$Y, x$d, 321L)
  H <- f2$he(p); s1 <- f1$score(theta); s2 <- f2$score(p)[, 1:P56, drop = FALSE]
  H1 <- e$inference_numeric_jacobian(f1$gr, theta, 1e-5)
  A <- rbind(cbind(H1, matrix(0, 15L, P56)), cbind(H[1:P56, P56 + 1:15], H[1:P56, 1:P56]))
  ix <- c(15L + 1:P56, 1:15); e$stacked_sandwich(cbind(s1, s2), A)$vcov[ix, ix]
}

i2s_objective <- function(e, x, theta, nodes) {
  f <- e$expanded_joint(x$Y, x$d, nodes); full <- function(psi) c(psi, theta)
  list(full = f, fn = function(psi) f$fn(full(psi)), gr = function(psi) f$gr(full(psi))[1:P56],
       he = function(psi) f$he(full(psi))[1:P56, 1:P56])
}

# Scaling for nlminb: square root of the Hessian diagonal at the start
sensitivity_scale <- function(H) {
  stopifnot(is.matrix(H), nrow(H) == ncol(H), all(is.finite(H)))
  sqrt(pmax(diag(H), 1e-8))
}

# BHHH, stops on the scaled gradient g'B^{-1}g
sensitivity_bhhh <- function(f,p,max_iterations=500L) {
  status <- 'BUDGET_EXHAUSTED'; accepted <- 0L; trace <- list()
  previous_change <- Inf; criterion <- NA_real_
  for(k in 0:max_iterations) {
    g<-f$gr(p);S<-f$score(p);B<-crossprod(S)
    stopifnot(all(is.finite(c(p,g,B))))
    # use B without the ridge here
    criterion<-tryCatch(sum(g*solve(B,g)),error=function(err) NA_real_)
    if(is.finite(criterion) && criterion>=0 && criterion<1e-8) {
      status<-'SCALED_GRADIENT_STOP';break
    }
    if(previous_change<1e-12) {status<-'RELATIVE_OBJECTIVE_STOP';break}
    if(k==max_iterations) break
    before<-f$fn(p);scale<-max(1,max(abs(diag(B))));moved<-FALSE
    for(ridge in c(0,1e-10,1e-8,1e-6,1e-4,1e-2,1)) {
      Br<-B+diag(ridge*scale,length(p))
      if(min(eigen(Br,symmetric=TRUE,only.values=TRUE)$values)<=1e-8)next
      direction<-solve(Br,g);descent<-sum(g*direction)
      if(!is.finite(descent)||descent<=0)next
      for(j in 0:19) {
        candidate<-p-direction*2^(-j)
        value<-tryCatch(f$fn(candidate),error=function(err) Inf)
        if(is.finite(value)&&value<=before-1e-4*2^(-j)*descent+1e-10) {
          p<-candidate;moved<-TRUE
          previous_change<-abs(before-value)/max(1,abs(before))
          trace[[length(trace)+1L]]<-list(iteration=k,criterion=criterion,
             relative_change=previous_change,ridge=ridge,fraction=2^(-j))
          break
        }
      }
      if(moved)break
    }
    if(!moved){status<-'STEP_FAILED';break}
    accepted<-accepted+1L
  }
  list(par=p,status=status,updates=accepted,iterations=k,trace=trace,
       scaled_gradient=criterion,relative_change=previous_change)
}

# Trust-region Newton
sensitivity_tr <- function(f, p, max_iterations=100L) {
  Delta <- 1; status <- 'BUDGET_EXHAUSTED'; accepted <- 0L; trace <- list()
  value <- f$fn(p)
  for (k in 0:max_iterations) {
    g <- f$gr(p); H <- f$he(p); H <- (H+t(H))/2
    stopifnot(all(is.finite(c(p,g,H))))
    eig <- eigen(H,symmetric=TRUE); ev <- eig$values
    if(min(ev)>1e-8 && max(ev)/min(ev)<1e10 && max(abs(g))<1e-7) {
      status <- 'TARGET_MET'; break
    }
    if(k==max_iterations) break
    if(Delta<1e-12) {status <- 'STEP_FAILED'; break}
    sub <- generic_tr_subproblem(ev,eig$vectors,g,Delta); step <- sub$step
    predicted <- -(sum(g*step)+.5*sum(step*drop(H%*%step)))
    if(is.finite(predicted) && predicted>=0 &&
       predicted<1e-12*max(1,abs(value)) && max(abs(g))<1e-7) {
      status <- 'PREDICTED_REDUCTION_STOP'; break
    }
    candidate <- p+step
    new_value <- tryCatch(f$fn(candidate),error=function(err) Inf)
    actual <- value-new_value
    valid <- is.finite(new_value) && is.finite(predicted) && predicted>0
    rho <- if(valid) actual/predicted else -Inf
    # the 1e-10 below allows for rounding error close to the optimum
    if(rho<.25) Delta <- .25*Delta else
      if(rho>.75 && sub$boundary) Delta <- min(2*Delta,100)
    successful <- valid && actual>1e-4*predicted-1e-10
    trace[[length(trace)+1L]] <- list(iteration=k,predicted=predicted,actual=actual,
      rho=rho,radius=Delta,accepted=successful,hard_case=sub$hard_case)
    if(successful) {p<-candidate;value<-new_value;accepted<-accepted+1L}
  }
  list(par=p,status=status,updates=accepted,iterations=k,trace=trace)
}

# Exact limit of the plug-in estimator, Equation (5), solved by Newton.
# sigma is the SD of an extra random WFH intercept (0 = none).
plugin_target <- function(e, X, psi0, theta0, sigma = 0, nodes = 161L, theta_plugin = theta0) {
  cc <- e$extended_comparison_choice_cache(list(X = X, cluster = seq_len(dim(X)[1]), people = dim(X)[1]))
  B <- 55L; pt <- pattern_table(e, theta0, nodes); pm <- pattern_table(e, theta_plugin, nodes)
  if (sigma > 0) {
    q <- e$normal_quadrature(21L); shift <- as.vector(outer(psi0[56] * pt$z, sigma * q$nodes, '+'))
    W <- do.call(cbind, lapply(q$weights, function(w) pt$W * w))
  } else { shift <- psi0[56] * pt$z; W <- pt$W }
  pr <- e$extended_comparison_choice_nodes(cc, c(psi0[1:B], 1), shift)$prob
  target <- lapply(pr, function(p) p %*% t(W))   # workdays x 125 patterns
  m <- pm$mean; w <- pt$p; psi <- psi0[1:56]
  for (it in 1:50) {
    q <- e$extended_comparison_choice_nodes(cc, psi, m)$prob
    r <- lapply(1:4, function(j) target[[j]] - q[[j]])
    g <- c(Reduce('+', lapply(1:4, function(j) drop(crossprod(cc$X[[j]], r[[j]] %*% w)))), sum(r[[2]] %*% (w * m)))
    if (it == 1L) g0 <- g
    H <- matrix(0, 56, 56)
    for (a in 1:4) {
      pa <- drop(q[[a]] %*% w); H[1:B, 1:B] <- H[1:B, 1:B] + crossprod(cc$X[[a]], cc$X[[a]] * pa)
      for (b in 1:4) H[1:B, 1:B] <- H[1:B, 1:B] - crossprod(cc$X[[a]], cc$X[[b]] * drop((q[[a]] * q[[b]]) %*% w))
    }
    ca <- drop(crossprod(cc$X[[2]], q[[2]] %*% (w * m)))
    for (a in 1:4) ca <- ca - drop(crossprod(cc$X[[a]], (q[[2]] * q[[a]]) %*% (w * m)))
    H[56, 1:B] <- H[1:B, 56] <- ca; H[56, 56] <- sum((q[[2]] * (1 - q[[2]])) %*% (w * m^2))
    if (max(abs(g)) < 1e-8) break
    psi <- psi + solve(H, g)
  }
  stopifnot(max(abs(g)) < 1e-7, min(eigen(H, symmetric = TRUE)$values) > 0)
  c2 <- (16 * sqrt(3) / (15 * pi))^2; v <- sum(pt$p * pt$var)
  list(alpha0 = psi0[56], sigma = sigma, alpha_target = psi[56], ratio = psi[56] / psi0[56], mean_posterior_variance = v,
       kappa_eq7 = 1 / sqrt(1 + c2 * psi0[56]^2 * v), kappa_with_person_effect = 1 / sqrt(1 + c2 * (psi0[56]^2 * v + sigma^2)),
       psi_target = psi, max_gradient = max(abs(g)), min_eigen = min(eigen(H, symmetric = TRUE)$values), score_at_psi0_alpha = g0[56])
}

# Standard errors, 321 nodes. The plug-in ones need numerical cross-derivatives, which is why they are slower.
se_joint <- function(e, x, p) {
  f <- e$expanded_joint(x$Y, x$d, 321L); sqrt(diag(e$stacked_sandwich(f$score(p), f$he(p))$vcov))
}

se_i2s <- function(e, x, p) sqrt(diag(vcov_i2s(e, x, p)))

se_plugin <- function(e, x, p) {
  theta <- p[P56 + 1:15]; psi <- p[1:P56]; f1 <- e$measurement_objective(x$Y, 321L)
  stage2 <- function(th) e$expanded_stage2(x$Y, x$d, th, 'SP', 321L); f2 <- stage2(theta)
  H1 <- e$inference_numeric_jacobian(f1$gr, theta, 1e-5)
  C <- e$inference_numeric_jacobian(function(th) stage2(th)$gr(psi), theta, 1e-5)
  A <- rbind(cbind(H1, matrix(0, 15L, P56)), cbind(C, f2$he(psi))); ix <- c(15L + 1:P56, 1:15)
  sqrt(diag(e$stacked_sandwich(cbind(f1$score(theta), f2$score(psi)), A)$vcov[ix, ix]))
}

# Estimators. x is a list with Y (indicators) and d (design with choices). fit_joint and fit_i2s try Newton
# from the start given and fall back to quasi-Newton then Newton if that does not converge.
fit_joint <- function(e, x, start) {
  f <- e$expanded_joint(x$Y, x$d, 161L)
  a <- e$expanded_polish(f, start, 30L)
  if (a$status != 'TARGET_MET') a <- e$expanded_polish(f, e$expanded_optimize(f, start, 1000L, 3000L, 1e-8)$par, 30L)
  list(par = a$par, ok = a$status == 'TARGET_MET', objective = f$fn(a$par))
}

fit_i2s <- function(e, x, theta, start) {
  f <- i2s_objective(e, x, theta, 161L)
  a <- e$expanded_polish(f, start, 30L)
  if (a$status != 'TARGET_MET') a <- e$expanded_polish(f, e$expanded_optimize(f, start, 1000L, 3000L, 1e-8)$par, 30L)
  list(par = c(a$par, theta), ok = a$status == 'TARGET_MET', objective = f$fn(a$par))
}

# Plug-in from generic starting values: measurement model, then choice model (quasi-Newton then Newton in both)
fit_plugin <- function(e, x) {
  theta <- e$measurement_pack(rep(1, 3), matrix(rep(c(-1.5, -.5, .5, 1.5), 3), 4, 3)); psi <- rep(0, P56)
  f1 <- e$analytic_measurement_objective(x$Y, 161L)
  a <- e$expanded_polish(f1, e$expanded_optimize(f1, theta, 1000L, 3000L, 1e-8)$par, 30L)
  f2 <- e$expanded_stage2(x$Y, x$d, a$par, 'SP', 161L)
  b <- e$expanded_polish(f2, e$expanded_optimize(f2, psi, 1000L, 3000L, 1e-8)$par, 30L)
  list(par = c(b$par, a$par), ok = a$status == 'TARGET_MET' && b$status == 'TARGET_MET')
}

