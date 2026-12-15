// Native kernel for the empirical panel. Missing responses are excluded from the updates.

// Gaussian-only observed-cell alternating least squares for matrix CV.
// The group model and normalization follow the preceding complete-data solver.
// Unlike its Newton step, unidentified group-factor coordinates use the
// Moore-Penrose minimum-norm solution, including zero before projection when
// no member of a group is observed at a date. Projection compensates current
// common loadings, so this zero convention concerns the PRE-projection fit.
// [[Rcpp::depends(RcppArmadillo)]]
// [[Rcpp::plugins(cpp17)]]
#include <RcppArmadillo.h>
#include <map>
#include <string>
#include <vector>
#include <sstream>

using arma::mat;
using arma::vec;
using arma::uvec;
using Rcpp::List;
using Rcpp::_;

namespace maskedgauss {

struct Pattern { uvec observed, targets; };

std::vector<Pattern> make_patterns(const arma::umat& obs, bool rows) {
  std::map<std::string, std::vector<arma::uword> > target_map;
  arma::uword n = rows ? obs.n_rows : obs.n_cols;
  arma::uword k = rows ? obs.n_cols : obs.n_rows;
  for (arma::uword a=0; a<n; ++a) {
    std::string key(k, '0');
    for (arma::uword b=0; b<k; ++b)
      if (rows ? obs(a,b) : obs(b,a)) key[b]='1';
    target_map[key].push_back(a);
  }
  std::vector<Pattern> out;
  for (const auto& kv : target_map) {
    std::vector<arma::uword> ids;
    for (arma::uword b=0; b<k; ++b) if (kv.first[b]=='1') ids.push_back(b);
    Pattern p;
    p.observed=arma::conv_to<uvec>::from(ids);
    p.targets=arma::conv_to<uvec>::from(kv.second);
    out.push_back(p);
  }
  return out;
}

struct State {
  uvec g;
  double w[2]={.5,.5};
  mat beta[2], lc[2], fc;
  std::vector<mat> f, lj[2];
  arma::uword N,T,K,rc;
  State(const List& p, arma::uword n, arma::uword t):N(n),T(t) {
    Rcpp::IntegerVector gi=p["g"];
    if(p.containsElementNamed("source_weights")) {
      Rcpp::NumericVector ww=p["source_weights"];
      if(ww.size()!=2 || ww[0]<0 || ww[1]<0 || std::abs(ww[0]+ww[1]-1)>1e-12) Rcpp::stop("Invalid source weights");
      w[0]=ww[0]; w[1]=ww[1];
    }
    List fs=p["f_list"], l1=p["lambda_1_list"], l2=p["lambda_2_list"];
    K=fs.size();
    if (!K || l1.size()!=K || l2.size()!=K || gi.size()!=N)
      Rcpp::stop("Invalid group list/label dimensions.");
    g.set_size(N);
    for (arma::uword i=0;i<N;++i) {
      if (gi[i]==NA_INTEGER || gi[i]<1 || gi[i]>(int)K)
        Rcpp::stop("g must be integer labels 1,...,K.");
      g(i)=gi[i]-1;
    }
    beta[0]=Rcpp::as<mat>(p["beta_1"]); beta[1]=Rcpp::as<mat>(p["beta_2"]);
    lc[0]=Rcpp::as<mat>(p["lambda_1c"]); lc[1]=Rcpp::as<mat>(p["lambda_2c"]);
    fc=Rcpp::as<mat>(p["f_c"]); rc=fc.n_cols;
    if (fc.n_rows!=T || !fc.is_finite()) Rcpp::stop("Invalid f_c.");
    for (int m=0;m<2;++m)
      if (lc[m].n_rows!=N || lc[m].n_cols!=rc || !lc[m].is_finite() ||
          beta[m].n_rows!=N || !beta[m].is_finite())
        Rcpp::stop("Invalid initial beta/common loadings.");
    for (arma::uword j=0;j<K;++j) {
      f.push_back(Rcpp::as<mat>(fs[j]));
      lj[0].push_back(Rcpp::as<mat>(l1[j])); lj[1].push_back(Rcpp::as<mat>(l2[j]));
      if (f[j].n_rows!=T || !f[j].is_finite()) Rcpp::stop("Invalid group factors.");
      for (int m=0;m<2;++m)
        if (lj[m][j].n_rows!=N || lj[m][j].n_cols!=f[j].n_cols || !lj[m][j].is_finite())
          Rcpp::stop("Invalid group loadings.");
    }
  }
  List pack() const {
    List fs(K), l1(K), l2(K), ranks(K);
    for (arma::uword j=0;j<K;++j) {
      fs[j]=f[j]; l1[j]=lj[0][j]; l2[j]=lj[1][j]; ranks[j]=(int)f[j].n_cols;
    }
    return List::create(_["source_weights"]=Rcpp::NumericVector::create(w[0],w[1]),_["g"]=g+1,_["beta_1"]=beta[0],_["beta_2"]=beta[1],
      _["lambda_1c"]=lc[0],_["lambda_2c"]=lc[1],_["f_c"]=fc,
      _["f_list"]=fs,_["lambda_1_list"]=l1,_["lambda_2_list"]=l2,_["r_list"]=ranks);
  }
  std::vector<uvec> members() const {
    std::vector<uvec> out(K);
    for (arma::uword j=0;j<K;++j) out[j]=arma::find(g==j);
    return out;
  }
  mat group_part(int m) const {
    mat z(N,T,arma::fill::zeros);
    for (arma::uword j=0;j<K;++j) {
      uvec ix=arma::find(g==j);
      if (ix.n_elem && f[j].n_cols) z.rows(ix)=lj[m][j].rows(ix)*f[j].t();
    }
    return z;
  }
};

mat symmetric_inverse(const mat& h, double reltol, bool allow_rank_deficiency,
                      int* rank_out=nullptr) {
  if (!h.n_rows) { if(rank_out) *rank_out=0; return mat(0,0); }
  mat hs=arma::symmatu(h), out;
  if (!allow_rank_deficiency && arma::inv_sympd(out,hs)) {
    if (rank_out) *rank_out=h.n_rows;
    return out;
  }
  vec d; mat v;
  if (!arma::eig_sym(d,v,hs)) Rcpp::stop("Symmetric eigensolver failed.");
  double maxd=std::max(0.0,d.max()), cutoff=maxd*reltol;
  vec inv(d.n_elem,arma::fill::zeros);
  int rank=0;
  for (arma::uword k=0;k<d.n_elem;++k) if (d(k)>cutoff && d(k)>0.0) {
    inv(k)=1.0/d(k); ++rank;
  }
  if (rank_out) *rank_out=rank;
  out=(v.each_row()%inv.t())*v.t();
  return out;
}

struct Engine {
  arma::uword N,T,nobs;
  mat y[2], mask, xb[2];
  arma::umat obs;
  std::vector<mat> design[2], binv[2];
  std::vector<Pattern> rp,cp;
  double reltol, yconstant;
  double w[2];
  bool audit;
  int deficient_updates=0, unsupported_updates=0, fj_rollbacks=0;
  double fc_norm_error=0.0, fj_projection_error=0.0;
  static constexpr double ridge_beta=.01, ridge_fc=1e-4, ridge_lc=1e-6, ridge_lj=1e-4;

  Engine(const arma::cube& x1,const arma::cube& x2,
         const Rcpp::NumericMatrix& y1,const Rcpp::NumericMatrix& y2,
         const Rcpp::LogicalMatrix& ob,State& p,double rt,bool au)
      :N(x1.n_rows),T(x1.n_cols),nobs(0),reltol(rt),yconstant(0),audit(au) {
    w[0]=p.w[0];w[1]=p.w[1];
    if (x2.n_rows!=N || x2.n_cols!=T || y1.nrow()!=N || y1.ncol()!=T ||
        y2.nrow()!=N || y2.ncol()!=T || ob.nrow()!=N || ob.ncol()!=T ||
        !x1.is_finite() || !x2.is_finite()) Rcpp::stop("Invalid X/Y/mask dimensions or nonfinite X.");
    if (!(reltol>0 && reltol<1)) Rcpp::stop("rank_tolerance must be in (0,1).");
    y[0].zeros(N,T); y[1].zeros(N,T); obs.zeros(N,T); mask.zeros(N,T);
    for (arma::uword t=0;t<T;++t) for (arma::uword i=0;i<N;++i) {
      if (ob(i,t)==NA_LOGICAL) Rcpp::stop("obs contains NA.");
      if (ob(i,t)) {
        // No read of either response is performed for a held-out cell.
        double a=w[0]>0?y1(i,t):0,b=w[1]>0?y2(i,t):0;
        if (!std::isfinite(a)||!std::isfinite(b)) Rcpp::stop("Observed responses must be finite.");
        y[0](i,t)=a; y[1](i,t)=b; obs(i,t)=1; mask(i,t)=1.0; ++nobs;
        yconstant+=.5*(w[0]*a*a+w[1]*b*b);
      }
    }
    if (!nobs) Rcpp::stop("No observed responses.");
    rp=make_patterns(obs,true); cp=make_patterns(obs,false);
    for (const auto& pat:rp) if (!pat.observed.n_elem) Rcpp::stop("Every country requires observed dates.");
    for (const auto& pat:cp) if (!pat.observed.n_elem) Rcpp::stop("Every date requires observed countries.");
    for (int m=0;m<2;++m) {
      const arma::cube& x=(m==0?x1:x2);
      if (p.beta[m].n_cols!=x.n_slices) Rcpp::stop("beta/X covariate dimensions differ.");
      design[m].resize(N); binv[m].resize(N);
      for (arma::uword i=0;i<N;++i) {
        mat xi(T,x.n_slices);
        for (arma::uword k=0;k<x.n_slices;++k) xi.col(k)=x.slice(k).row(i).t();
        design[m][i]=xi;
        uvec ti=arma::find(obs.row(i).t()>0);
        mat xo=xi.rows(ti);
        binv[m][i]=symmetric_inverse(xo.t()*xo+ridge_beta*arma::eye(x.n_slices,x.n_slices),reltol,false);
      }
      xb[m].set_size(N,T);
    }
    update_xb(p);
  }
  void update_xb(const State& p) {
    for (int m=0;m<2;++m) for (arma::uword i=0;i<N;++i)
      xb[m].row(i)=(design[m][i]*p.beta[m].row(i).t()).t();
  }
  mat prediction(const State& p,int m) const {
    return xb[m]+p.lc[m]*p.fc.t()+p.group_part(m);
  }
  double sse(const State& p) const {
    double out=0;
    for (int m=0;m<2;++m) {
      mat e=(y[m]-prediction(p,m))%mask;
      out+=2*w[m]*arma::accu(arma::square(e));
    }
    return out;
  }
  void beta(State& p) {
    for (int m=0;m<2;++m) {
      mat residual=(y[m]-p.lc[m]*p.fc.t()-p.group_part(m))%mask;
      for (arma::uword i=0;i<N;++i)
        p.beta[m].row(i)=(binv[m][i]*design[m][i].t()*residual.row(i).t()).t();
    }
    update_xb(p);
  }
  void common_factor(State& p) {
    if (!p.rc) return;
    mat rhs(T,p.rc,arma::fill::zeros);
    for (int m=0;m<2;++m) rhs+=w[m]*((y[m]-xb[m]-p.group_part(m))%mask).t()*p.lc[m];
    for (const auto& pat:cp) {
      mat h= ridge_fc*arma::eye(p.rc,p.rc);
      for (int m=0;m<2;++m) { mat lc=p.lc[m].rows(pat.observed); h+=w[m]*lc.t()*lc; }
      p.fc.rows(pat.targets)=rhs.rows(pat.targets)*symmetric_inverse(h,reltol,false);
    }
    mat before[2];
    if(audit) for(int m=0;m<2;++m) before[m]=p.lc[m]*p.fc.t();
    mat cf=p.fc.t()*p.fc/double(T);
    mat cl=(2*w[0]*p.lc[0].t()*p.lc[0]+2*w[1]*p.lc[1].t()*p.lc[1])/double(N);
    vec d; mat v;
    if(!arma::eig_sym(d,v,arma::symmatu(cf))) Rcpp::stop("Fc normalization failed.");
    d=arma::clamp(d,1e-8,arma::datum::inf);
    mat s=(v.each_row()%arma::sqrt(d).t())*v.t();
    mat is=(v.each_row()%(1/arma::sqrt(d)).t())*v.t();
    mat a=s*cl*s, u; vec dd;
    if(!arma::eig_sym(dd,u,arma::symmatu(a))) Rcpp::stop("Common loading normalization failed.");
    for(int m=0;m<2;++m) p.lc[m]=p.lc[m]*s*u;
    p.fc=p.fc*is*u;
    if(audit) for(int m=0;m<2;++m)
      fc_norm_error=std::max(fc_norm_error,arma::abs(before[m]-p.lc[m]*p.fc.t()).max());
  }
  void group_factor(State& p) {
    std::vector<uvec> members=p.members();
    mat oldlc[2]={p.lc[0],p.lc[1]}; std::vector<mat> oldf=p.f;
    double before_sse=sse(p);
    mat residual[2];
    for(int m=0;m<2;++m) residual[m]=(y[m]-xb[m]-p.lc[m]*p.fc.t())%mask;
    for(arma::uword j=0;j<p.K;++j) {
      arma::uword r=p.f[j].n_cols;
      if(!r) continue;
      mat rhs(T,r,arma::fill::zeros);
      if(members[j].n_elem) for(int m=0;m<2;++m)
        rhs+=w[m]*residual[m].rows(members[j]).t()*p.lj[m][j].rows(members[j]);
      for(const auto& pat:cp) {
        std::vector<arma::uword> ids;
        for(arma::uword k:pat.observed) if(p.g(k)==j) ids.push_back(k);
        if(ids.empty()) {
          p.f[j].rows(pat.targets).zeros(); unsupported_updates+=pat.targets.n_elem;
          deficient_updates+=pat.targets.n_elem;
        } else {
          uvec ix=arma::conv_to<uvec>::from(ids);
          mat h(r,r,arma::fill::zeros);
          for(int m=0;m<2;++m) { mat l=p.lj[m][j].rows(ix); h+=w[m]*l.t()*l; }
          int rank=0; mat hi=symmetric_inverse(h,reltol,true,&rank);
          if(rank<(int)r) deficient_updates+=pat.targets.n_elem;
          p.f[j].rows(pat.targets)=rhs.rows(pat.targets)*hi;
        }
      }
    }
    mat prior[2];
    if(audit) for(int m=0;m<2;++m) prior[m]=p.lc[m]*p.fc.t()+p.group_part(m);
    if(p.rc) {
      mat gram=p.fc.t()*p.fc+1e-8*arma::eye(p.rc,p.rc);
      mat inv=symmetric_inverse(gram,reltol,false);
      for(arma::uword j=0;j<p.K;++j) if(p.f[j].n_cols && members[j].n_elem) {
        mat c=(inv*p.fc.t()*p.f[j]).t();
        for(int m=0;m<2;++m) p.lc[m].rows(members[j])+=p.lj[m][j].rows(members[j])*c;
        p.f[j]-=p.fc*c.t();
      }
    }
    if(audit) for(int m=0;m<2;++m)
      fj_projection_error=std::max(fj_projection_error,
        arma::abs(prior[m]-p.lc[m]*p.fc.t()-p.group_part(m)).max());
    double after_sse=sse(p);
    // Exact Gaussian least squares is monotone. A numerical failure restores
    // the previous state, never a state selected using held-out responses.
    if(!std::isfinite(after_sse) || after_sse>before_sse+1e-9*(1+before_sse)) {
      p.f=oldf; p.lc[0]=oldlc[0]; p.lc[1]=oldlc[1]; ++fj_rollbacks;
    }
  }
  void common_loading(State& p) {
    if(!p.rc) return;
    mat rhs[2];
    for(int m=0;m<2;++m) rhs[m]=((y[m]-xb[m]-p.group_part(m))%mask)*p.fc;
    for(const auto& pat:rp) {
      mat ff=p.fc.rows(pat.observed);
      mat hi=symmetric_inverse(ff.t()*ff+ridge_lc*arma::eye(p.rc,p.rc),reltol,false);
      for(int m=0;m<2;++m) p.lc[m].rows(pat.targets)=rhs[m].rows(pat.targets)*hi;
    }
  }
  void group_loading(State& p) {
    mat residual[2];
    for(int m=0;m<2;++m) residual[m]=(y[m]-xb[m]-p.lc[m]*p.fc.t())%mask;
    // Each country is fitted against every group, as in the original solver.
    for(arma::uword j=0;j<p.K;++j) {
      arma::uword r=p.f[j].n_cols;
      if(!r) continue;
      mat rhs[2]; for(int m=0;m<2;++m) rhs[m]=residual[m]*p.f[j];
      for(const auto& pat:rp) {
        mat ff=p.f[j].rows(pat.observed);
        mat hi=symmetric_inverse(ff.t()*ff+ridge_lj*arma::eye(r,r),reltol,false);
        for(int m=0;m<2;++m) p.lj[m][j].rows(pat.targets)=rhs[m].rows(pat.targets)*hi;
      }
    }
  }
  void group(State& p) {
    mat residual[2]; for(int m=0;m<2;++m) residual[m]=y[m]-xb[m]-p.lc[m]*p.fc.t();
    mat loss(N,p.K,arma::fill::zeros);
    for(arma::uword j=0;j<p.K;++j) for(int m=0;m<2;++m) {
      mat e=(residual[m]-p.lj[m][j]*p.f[j].t())%mask;
      loss.col(j)+=w[m]*arma::sum(arma::square(e),1);
    }
    for(arma::uword i=0;i<N;++i) p.g(i)=loss.row(i).index_min();
  }
  void step(State& p,const std::string& block) {
    if(block=="beta") beta(p);
    else if(block=="fc") common_factor(p);
    else if(block=="fj") group_factor(p);
    else if(block=="lambda_c") common_loading(p);
    else if(block=="lambda_j") group_loading(p);
    else if(block=="group") group(p);
    else if(block=="all") { beta(p); common_factor(p); group_factor(p); common_loading(p); group_loading(p); group(p); }
    else Rcpp::stop("Unknown block; use beta, fc, fj, lambda_c, lambda_j, group, or all.");
  }
  List diagnostics(const State& p) const {
    arma::imat counts(p.K,T,arma::fill::zeros), ranks(p.K,T,arma::fill::zeros);
    int unsupported=0, deficient=0, hidden_unsupported=0;
    for(arma::uword j=0;j<p.K;++j) for(const auto& pat:cp) {
      std::vector<arma::uword> ids;
      for(arma::uword k:pat.observed) if(p.g(k)==j) ids.push_back(k);
      int rank=0; arma::uword r=p.f[j].n_cols;
      if(r && ids.size()) {
        uvec ix=arma::conv_to<uvec>::from(ids); mat h(r,r,arma::fill::zeros);
        for(int m=0;m<2;++m) { mat ll=p.lj[m][j].rows(ix); h+=w[m]*ll.t()*ll; }
        symmetric_inverse(h,reltol,true,&rank);
      }
      for(arma::uword t:pat.targets) {
        counts(j,t)=ids.size(); ranks(j,t)=rank;
        if(r && ids.empty()) {
          ++unsupported;
          for(arma::uword i=0;i<N;++i) if(p.g(i)==j&&!obs(i,t)) ++hidden_unsupported;
        }
        if(rank<(int)r) ++deficient;
      }
    }
    return List::create(_["observed_group_time_counts"]=counts,
      _["group_time_information_rank"]=ranks,_["unsupported_group_times"]=unsupported,
      _["rank_deficient_group_times"]=deficient,_["hidden_cells_in_unsupported_group_times"]=hidden_unsupported,
      _["rank_deficient_update_count"]=deficient_updates,_["unsupported_update_count"]=unsupported_updates,
      _["fj_numerical_rollbacks"]=fj_rollbacks,_["fc_normalization_max_error"]=audit?fc_norm_error:NA_REAL,
      _["fj_projection_max_error"]=audit?fj_projection_error:NA_REAL,
      _["n_observed_cells"]=(double)nobs,_["n_observed_source_responses"]=double((w[0]>0)+(w[1]>0))*nobs,
      _["rank_tolerance"]=reltol,
      _["unidentified_factor_rule"]="minimum-norm before common-factor projection; compensation preserves point predictions",
      _["ridges"]=Rcpp::NumericVector::create(_["beta"]=ridge_beta,_["fc"]=ridge_fc,_["fj"]=0.,_["lambda_c"]=ridge_lc,_["lambda_j"]=ridge_lj));
  }
};

std::string sizes_string(const State& p) {
  std::ostringstream out;
  for(arma::uword j=0;j<p.K;++j) {if(j)out<<"/";out<<arma::accu(p.g==j);}
  return out.str();
}
} // namespace maskedgauss

// [[Rcpp::export]]
Rcpp::List masked_gaussian_step_cpp(const arma::cube& X1,const arma::cube& X2,
  const Rcpp::NumericMatrix& Y1,const Rcpp::NumericMatrix& Y2,
  const Rcpp::LogicalMatrix& obs,const Rcpp::List& params,
  std::string block="all",double rank_tolerance=1e-10,bool audit_normalization=true) {
  maskedgauss::State p(params,X1.n_rows,X1.n_cols);
  maskedgauss::Engine e(X1,X2,Y1,Y2,obs,p,rank_tolerance,audit_normalization);
  double before=e.sse(p); e.step(p,block); double after=e.sse(p);
  return List::create(_["params"]=p.pack(),_["sse_before"]=before,_["sse"]=after,
    _["loglik"]=e.yconstant-.25*after,_["eta1"]=e.prediction(p,0),_["eta2"]=e.prediction(p,1),
    _["diagnostics"]=e.diagnostics(p));
}

// [[Rcpp::export]]
Rcpp::List masked_gaussian_fit_cpp(const arma::cube& X1,const arma::cube& X2,
  const Rcpp::NumericMatrix& Y1,const Rcpp::NumericMatrix& Y2,
  const Rcpp::LogicalMatrix& obs,const Rcpp::List& params,
  int max_iter=1000,double tol=1e-7,int min_updates=10,int stable_rounds=3,
  bool keep_trace=false,double rank_tolerance=1e-10,bool audit_normalization=false) {
  if(max_iter<2 || tol<=0 || min_updates<1 || stable_rounds<1)
    Rcpp::stop("Invalid convergence controls.");
  maskedgauss::State p(params,X1.n_rows,X1.n_cols);
  maskedgauss::Engine e(X1,X2,Y1,Y2,obs,p,rank_tolerance,audit_normalization);
  double sse=e.sse(p), delta=NA_REAL;
  bool converged=false; int iter=1, gs=0, small=0, decreases=0;
  std::vector<int> ti,tc; std::vector<double> tl,td; std::vector<std::string> ts;
  if(keep_trace) {ti.push_back(1);tc.push_back(NA_INTEGER);tl.push_back(e.yconstant-.25*sse);td.push_back(NA_REAL);ts.push_back(maskedgauss::sizes_string(p));}
  while(iter<max_iter) {
    if(iter%10==0) Rcpp::checkUserInterrupt();
    uvec oldg=p.g; double old=sse;
    e.step(p,"all"); ++iter; sse=e.sse(p);
    if(!std::isfinite(sse)) Rcpp::stop("Nonfinite observed training objective.");
    int changed=arma::accu(oldg!=p.g);
    delta=.25*std::abs(sse-old)/double(e.nobs);
    gs=(changed==0)?gs+1:0; small=(delta<tol)?small+1:0;
    if(sse>old+4e-8) ++decreases;
    if(keep_trace) {ti.push_back(iter);tc.push_back(changed);tl.push_back(e.yconstant-.25*sse);td.push_back(delta);ts.push_back(maskedgauss::sizes_string(p));}
    if(iter-1>=min_updates && gs>=stable_rounds && small>=stable_rounds) {converged=true;break;}
  }
  bool nonempty=true; for(arma::uword j=0;j<p.K;++j) if(!arma::any(p.g==j)) nonempty=false;
  Rcpp::RObject trace=R_NilValue;
  if(keep_trace) trace=Rcpp::DataFrame::create(_["iter"]=ti,_["loglik"]=tl,_["delta_per_obs"]=td,_["changed"]=tc,_["group_sizes"]=ts);
  return List::create(_["params"]=p.pack(),_["converged"]=converged,
    _["stop_reason"]=converged?"stable_groups_and_objective":"max_iter",
    _["final_delta_per_obs"]=delta,_["stable_group_rounds"]=gs,
    _["small_objective_rounds"]=small,_["objective_decreases"]=decreases,
    _["trace"]=trace,_["loglik"]=e.yconstant-.25*sse,_["sse"]=sse,_["iter"]=iter,
    _["valid"]=nonempty&&std::isfinite(sse),_["weights"]=Rcpp::NumericVector::create(p.w[0],p.w[1]),
    _["diagnostics"]=e.diagnostics(p));
}
