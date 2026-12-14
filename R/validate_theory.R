#' Numerical checks of the paper's results
#'
#' \code{validate_theory} runs the checks for designs with equal replication and block
#' sizes (return probabilities, the closed-form floor and its truncation, spectral
#' representations and the trace, rank and tree bounds, cycle coefficients,
#' weighted concurrence identities, switch comparisons, the chain bound and a small
#' exhaustive class). \code{validate_general} runs the checks for unequal margins
#' (series identity, mean-direction bound, design, tree and chain return
#' probabilities, the bound with the design's own tree moments, the cone-program
#' relaxation, agreement with the closed form for equal margins, and exhaustive
#' classes). Each stops at the first failure. They are numerical checks of
#' identities and inequalities; the paper's proofs establish the results.
#' \code{validate_general} takes a long time (hours for the constant-degree and
#' exhaustive parts).
#'
#' @param seed Random seed.
#' @param n_random Number of random designs for the randomized checks.
#' @param exhaustive Include the exhaustive small class.
#' @return A data frame of the checks that passed.
#' @keywords internal
validate_theory <- function(seed=10421L,n_random=20L,exhaustive=TRUE) {
  set.seed(seed)
  log<-list(); pass<-function(name,n=1L) { log[[length(log)+1L]]<<-data.frame(test=name,cases=n,status='PASS'); message('PASS: ',name,' (',n,')') }
  # S.1: independent radial return recursion, closed form, spectral support, truncation.
  for(pair in list(c(2,3),c(2,4),c(3,4),c(4,6),c(3,3),c(4,2))) {
    r<-pair[1];m<-pair[2];b<-return_probs(r,m,1024L);kap<-(sqrt(r-1)+sqrt(m-1))^2/(r*m)
    close_enough(b[1:3],c(1,1/m,1/m^2+(m-1)/(r*m^2)))
    close_enough(sum(b)/r,m*(r-1)/(r*((r-1)*(m-1)-1)),atol=1e-6)
    stopifnot(all(diff(b)<=1e-12),all(b<=kap^(seq_along(b)-1L)+1e-12))
    for(N in c(40,80,160,320,640)) {
      f<-tree_floor(N,r,m);L<-ceiling(log(N)/abs(log(kap)))
      err<-sum(b)/r-f$Q/N
      stopifnot(err>=-1e-9,err<=(kap^(L+1)/(1-kap)+(L+1)/N)/r+1e-9)
    }
  };pass('Radial returns, corrected b2, Green function, uniform floor remainder',6L)
  # Exact reproduction of Table 2 floor, independent of graph construction.
  refs<-utils::read.csv(reference_file('finite_designs.csv'))
  for(N in unique(refs$N)){f<-tree_floor(N,2,4);x<-refs[refs$N==N,][1,];close_enough(f$Q,x$tree_floor_Q);stopifnot(f$k==x$truncation)}
  pass('All Table 2 truncation indices and deterministic floors',length(unique(refs$N)))
  # Biregular random designs; general r,m via binary margin-preserving switches.
  random_A<-function(N,r,m) {
    J<-as.integer(N*r/m);stopifnot(N*r==J*m,r<=J)
    for(trial in seq_len(30L)) {
      A<-matrix(0,N,J);idx<-seq_len(N*r)-1L;A[cbind(idx%/%r+1L,idx%%J+1L)]<-1
      for(k in seq_len(30L*N)) {i<-sample.int(N,2L);x<-which(A[i[1],]==1&A[i[2],]==0);y<-which(A[i[2],]==1&A[i[1],]==0);if(!length(x)||!length(y)) next;x<-x[sample.int(length(x),1)];y<-y[sample.int(length(y),1)];A[i[1],x]<-A[i[2],y]<-0;A[i[1],y]<-A[i[2],x]<-1}
      stopifnot(all(rowSums(A)==r),all(colSums(A)==m));p<-eigen(tcrossprod(A)/(r*m),symmetric=TRUE,only.values=TRUE)$values
      if(p[2]<1-1e-8) return(A)
    };stop('Unable to construct connected margins')
  }
  # Theorem 1, (4)--(7), (13)--(15): direct information matrices vs spectral criteria.
  for(case in seq_len(n_random)) {
    pair<-list(c(2,3),c(2,4),c(3,4),c(4,3))[[1L+(case-1L)%%4L]];r<-pair[1];m<-pair[2];N<-48L
    A<-random_A(N,r,m);J<-ncol(A);P<-tcrossprod(A)/(r*m);ev<-eigen(P,symmetric=TRUE,only.values=TRUE)$values;p<-pmax(0,ev[-1]);b<-return_probs(r,m,8L)
    close_enough(ev[1],1);close_enough(tr(diag(r,N)-tcrossprod(A)/m),N*r-J)
    stopifnot(all(vapply(0:8,function(t)sum(ev^t)/N>=b[t+1]-1e-9,logical(1))))
    lam<-tcrossprod(A);diag(lam)<-0;D4<-sum(lam*(lam-1));n4<-sum(choose(lam[upper.tri(lam)],2));close_enough(D4,4*n4)
    close_enough(tr(P%*%P),(N*r^2+J*m*(m-1)+D4)/(r*m)^2)
    for(theta in c(0,.001,.01,.1,.5,.9,1)) {
      F<-sum(1/(1-theta*p))/N;f<-tree_floor(N,r,m,theta)$F;stopifnot(F>=f-1e-9)
      mu<-mean(p);E<-F-(N-1)/(N*(1-theta*mu));E1<-sum(1/(1-p))/N-(N-1)/(N*(1-mu));rhs<-theta^2*sum((p-mu)^2/(1-theta*p))/(N*(1-theta*mu)^2)
      close_enough(E,rhs);stopifnot(E<=theta^2*E1+1e-9)
    }
    q<-full_Q(A);stopifnot(q>=max(trace_rank_floor(N,r,m),tree_floor(N,r,m)$Q)-1e-8)
    for(rho in c(0,.5,2))for(zeta in c(0,1)){h<-r+zeta;theta<-r*m/(h*(m+rho));close_enough(full_Q(A,rho,zeta),sum(1/(1-theta*p))/h)}
  };pass('Trace/rank/tree bounds, spectral representation, D4, exact quadratic attenuation',n_random)
  # Girth hierarchy: simple block graphs have incidence girth >= 6; triangles in block graph are incidence 6-cycles.
  for(i in seq_len(n_random)) {
    E<-randomize_connected(regular_seed(24,4),1000L);A<-incidence(E);N<-nrow(A);P<-tcrossprod(A)/8;H<-edge_H(E);b<-return_probs(2,4,3)
    close_enough(tr(P)/N,b[2]);close_enough(tr(P%*%P)/N,b[3]);n6<-tr(H%*%H%*%H)/6
    close_enough(tr(P%*%P%*%P)/N-b[4],6*n6/(N*8^3))
  };pass('No-four-cycle and six-cycle coefficients',n_random)
  # Proposition 1: independently count weighted repeated concurrences, including parallel block edges.
  base<-load_base();E<-base$E;sw<-base$sw;E2<-apply_switch(E,sw)
  for(edges in list(E,E2,rbind(E,E[1,]),randomize_connected(regular_seed(18,4),1000L))) {
    A<-incidence(edges);N<-nrow(A);d<-colSums(A);r<-2;P<-diag(N)-1/N
    for(rho in c(0,.5,2,sqrt(N),20,100)) {
      w<-1/(d+rho);B<-tcrossprod(sweep(A,2,sqrt(w),'*'));t<-drop(A%*%w)
      # sum over blocks j != l via independent common-treatment counts.
      S<-crossprod(A);diag(S)<-0;defect<-sum(outer(w,w)*S*(S-1))
      K<-sum(d*(d-1)*w^2)-r^2+2*r*rho/N*sum(d*w)
      close_enough(tr(P%*%B%*%B),K+defect+(1-rho^2/N)*sum(t^2))
      close_enough(rowSums(B),r-rho*t)
      close_enough(tr(P%*%B),sum(d*w)-sum(d*d*w)/N)
      for(zeta in c(0,1))close_enough(full_Q(A,rho,zeta),dual_Q(edges,rho,zeta))
    }
  };pass('Projected weighted moment and dual identity, including repeated concurrences',24L)
  # Theorem 2: verify graph moment cancellations independently of criterion differences.
  moment<-function(E,h) {H<-edge_H(E);d<-rowSums(H);K<-diag(d)+H;L<-diag(d)-K/h;M<-diag(length(d));out<-numeric(5);for(k in 0:4){out[k+1]<-tr(K%*%M);M<-M%*%L};out}
  d<-rowSums(edge_H(E));a<-d[sw[1]];b<-d[sw[3]]
  for(h in c(2,2.5,3,4)){dif<-moment(E2,h)-moment(E,h);close_enough(dif[1:3],rep(0,3));close_enough(dif[4],2*(h-1)*(h-2)*(a-b)^2/h^3);if(h==2)close_enough(dif[5],-2*(a+b-3)*(a-b)^2/16)}
  for(zeta in c(0,1,2))for(rho in c(.5,1,2,5,20))close_enough(switch_delta(E,sw,rho,zeta),dual_Q(E2,rho,zeta)-dual_Q(E,rho,zeta),atol=1e-9,rtol=1e-7)
  pass('Switch trace cancellations and stable rank-two differences',19L)
  # Corollary 2: signs and scaled limit along growing admissible graph lifts. This is not a proof of global optimality.
  signs<-list()
  for(k in c(1,4,16,64,256)) {
    G<-cyclic_lift(E,k,base$twist);N<-nrow(G);Gp<-apply_switch(G,sw);assert_graph(Gp,tabulate(c(G),nbins=max(G)))
    for(zeta in c(0,1)){h<-2+zeta;crit<-if(zeta==0)(N*(a+b-3)/8)^(1/3) else sqrt(N*(h-1)*(h-2))/h
      for(t in c(.5,.8,1,1.2,2)){rho<-t*crit;dq<-switch_delta(G,sw,rho,zeta);scaled<-dq*N*h^3*rho^2/(2*(a-b)^2);target<-1-t^(-(if(zeta==0)3 else 2));signs[[length(signs)+1L]]<-data.frame(N=N,zeta=zeta,t=t,rho=rho,delta_Q=dq,scaled=scaled,limit=target,error=scaled-target)}}
  }
  signs<-do.call(rbind,signs)
  last<-signs[signs$N==max(signs$N)&signs$t!=1,];stopifnot(all(sign(last$scaled)==sign(last$limit)))
  pass('Growing high-girth switch comparisons; limiting signs at largest N',nrow(signs))
  # Proposition 2: independent path eigenspectrum, Green inverse, and compression.
  for(l in 2:80) {
    n<-l-1;T<-diag(n);if(n>1){T[cbind(1:(n-1),2:n)]<--.5;T[cbind(2:n,1:(n-1))]<--.5}
    V<-solve(T);green<-2*outer(1:n,1:n,pmin)*(l-outer(1:n,1:n,pmax))/l;close_enough(V,green)
    close_enough(tr(V),(l*l-1)/3);close_enough(sum(V),(l^3-l)/6);close_enough(sum(rowSums(V)^2),(l^5-l)/30)
    if(n>1){U<-qr.Q(qr(stats::contr.helmert(n)));close_enough(tr(solve(crossprod(U,T%*%U))),2*(l*l-4)/15)}
  };pass('Dirichlet chain Green function and mean-zero inverse trace',79L)
  # Check full graph chain bound on different random cores and all chain allocations.
  for(i in seq_len(min(n_random,6L))){E<-randomize_connected(regular_seed(20,6),2000L);E<-E[sample.int(nrow(E)),,drop=FALSE]
    for(s in c(24,12,6,3,1)){x<-subdivide(E,s,24L);N<-nrow(x$E);J<-max(x$E);q<-fixed_Q(x$E);lb<-(N-J)/2+2/15*sum(x$lens^2-4);stopifnot(q>=lb-1e-8);close_enough(q,full_Q(incidence(x$E)))}}
  pass('Dual Kemeny criterion and chain bound on independently generated cores',min(n_random,6L)*5L)
  # Exhaustive tiny SIMPLE regular class (not a claim about larger or unrestricted designs).
  if(exhaustive){J<-6L;m<-3L;N<-9L;allE<-t(utils::combn(J,2));subs<-utils::combn(nrow(allE),N);vals<-numeric();f<-tree_floor(N,2,m)$Q
    for(i in seq_len(ncol(subs))){E<-allE[subs[,i],,drop=FALSE];if(any(tabulate(c(E),J)!=m)||!connected(E,J))next;vals<-c(vals,fixed_Q(E))}
    stopifnot(length(vals)>0,min(vals)>=f-1e-9,all((vals-min(vals))/min(vals)<=(vals-f)/f+1e-9));pass('Exhaustive tiny-class lower bound and certificate',length(vals))}
  do.call(rbind,log)
}
