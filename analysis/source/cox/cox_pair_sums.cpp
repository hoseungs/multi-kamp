#include <Rcpp.h>
#include <algorithm>
#include <array>
#include <cmath>
#include <vector>

// Translation-corrected KAMP sums for the specified five radii in a unit square.
// Horizontal strips have height 1/8. A pair within 0.25 lies in the same
// strip or at most two strips away. The x ordering also limits the search.
// A common row permutation leaves the conditional moment formulas unchanged.
namespace {
struct Cell { double x, y; bool target; };
struct Strip {
  std::vector<double> x, y;
  std::vector<int> mark;
  int start;
};
}

// [[Rcpp::export]]
Rcpp::List cox_pair_sums(Rcpp::NumericVector x, Rcpp::NumericVector y,
                         Rcpp::LogicalVector immune) {
  const int n=x.size();
  if (n!=y.size() || n!=immune.size()) Rcpp::stop("Bad point arrays.");
  std::vector<Cell> data;
  data.reserve(n);
  for (int i=0; i<n; ++i) {
    if (!(x[i]>0 && x[i]<1 && y[i]>0 && y[i]<1) || immune[i]==NA_LOGICAL)
      Rcpp::stop("Expected simulated points in the open unit square.");
    data.push_back({x[i], y[i], immune[i]!=0});
  }
  std::sort(data.begin(), data.end(),
            [](const Cell &a, const Cell &b) {return a.x < b.x;});
  std::array<Strip,8> band;
  for (const Cell &cell : data) {
    Strip &s=band[static_cast<int>(8*cell.y)];
    s.x.push_back(cell.x);
    s.y.push_back(cell.y);
    s.mark.push_back(cell.target);
  }
  int next=0;
  for (Strip &s: band) { s.start=next; next+=s.x.size(); }
  Rcpp::NumericMatrix rows(n,5);
  Rcpp::NumericVector obs(5), sq(5), ct(5);
  for (int s=0; s<8; ++s) {
    const Strip &p=band[s];
    for (int t=s; t<=std::min(7,s+2); ++t) {
      const Strip &q=band[t];
      const double *xx=q.x.data(), *yy=q.y.data();
      const int len=q.x.size(), nrow=p.x.size();
      double *r0=rows.begin()+q.start, *r1=r0+n, *r2=r1+n, *r3=r2+n, *r4=r3+n;
      int lo=0, hi=0;
      for (int i=0; i<nrow; ++i) {
        const double px=p.x[i], py=p.y[i];
        if (s==t) lo=i+1;
        else while (lo<len && px-xx[lo]>.25) ++lo;
        while (hi<len && xx[hi]-px<=.25) ++hi;
        double a=0,b=0,c=0,d=0,e=0, aa=0,bb=0,cc=0,dd=0,ee=0;
        double ca=0,cb=0,ccn=0,cd=0,ce=0;
        // All included pairs have weights <= 1/.75^2, below the cap.
        #pragma omp simd reduction(+:a,b,c,d,e,aa,bb,cc,dd,ee,ca,cb,ccn,cd,ce)
        for (int j=lo; j<hi; ++j) {
          const double dx=std::abs(xx[j]-px), dy=std::abs(yy[j]-py);
          const double dist=std::sqrt(dx*dx+dy*dy);
          const double w=1.0/((1.0-dx)*(1.0-dy));
          const double w0=dist<=.05 ? w : 0.0, w1=dist<=.10 ? w : 0.0;
          const double w2=dist<=.15 ? w : 0.0, w3=dist<=.20 ? w : 0.0;
          const double w4=dist<=.25 ? w : 0.0;
          a+=w0; b+=w1; c+=w2; d+=w3; e+=w4;
          r0[j]+=w0; r1[j]+=w1; r2[j]+=w2; r3[j]+=w3; r4[j]+=w4;
          aa+=w0*w0; bb+=w1*w1; cc+=w2*w2; dd+=w3*w3; ee+=w4*w4;
          ca+=dist<=.05; cb+=dist<=.10; ccn+=dist<=.15; cd+=dist<=.20; ce+=dist<=.25;
        }
        int u=p.start+i;
        rows(u,0)+=a; rows(u,1)+=b; rows(u,2)+=c; rows(u,3)+=d; rows(u,4)+=e;
        sq[0]+=2*aa; sq[1]+=2*bb; sq[2]+=2*cc; sq[3]+=2*dd; sq[4]+=2*ee;
        ct[0]+=2*ca; ct[1]+=2*cb; ct[2]+=2*ccn; ct[3]+=2*cd; ct[4]+=2*ce;
        if (p.mark[i]) {
          for (int j=lo; j<hi; ++j) if (q.mark[j]) {
            double dx=std::abs(xx[j]-px), dy=std::abs(yy[j]-py);
            double dist=std::sqrt(dx*dx+dy*dy);
            if (dist>.25) continue;
            double w=2.0/((1.0-dx)*(1.0-dy));
            if (dist<=.05) obs[0]+=w;
            if (dist<=.10) obs[1]+=w;
            if (dist<=.15) obs[2]+=w;
            if (dist<=.20) obs[3]+=w;
            obs[4]+=w;
          }
        }
      }
    }
  }
  return Rcpp::List::create(Rcpp::_["row_sums"]=rows,Rcpp::_["R1_diag"]=sq,
                            Rcpp::_["T_observed"]=obs,Rcpp::_["pair_counts"]=ct);
}
