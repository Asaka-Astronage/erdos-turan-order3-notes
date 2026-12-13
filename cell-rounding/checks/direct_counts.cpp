// Exact ordered counts. All operations use integer coordinates. p<=257, k<=4p.
#include <cstdint>
#include <vector>
#include <algorithm>
using std::int64_t;
extern "C" int ordered(const int64_t* a, int k, int p, int64_t* out) {
  if(p<5 || p>257 || k<=0 || k>4*p) return 1;
  const int n=p*p*p;
  std::vector<int> pair(n,0), tri(n,0);
  std::vector<int> x(k),y(k),z(k);
  auto red=[p](int t){return t>=p?t-p:t;};
  for(int i=0;i<k;i++) {
    x[i]=a[3*i]; y[i]=a[3*i+1]; z[i]=a[3*i+2];
    if(x[i]<0 || x[i]>=p || y[i]<0 || y[i]>=p || z[i]<0 || z[i]>=p) return 2;
  }
  for(int i=0;i<k;i++) for(int j=i;j<k;j++) {
    const int u=red(x[i]+x[j]), v=red(y[i]+y[j]), w=red(z[i]+z[j]);
    pair[(u*p+v)*p+w]+=i==j?1:2;
    for(int l=j;l<k;l++) {
      const int pos=(red(u+x[l])*p+red(v+y[l]))*p+red(w+z[l]);
      tri[pos]+=(i==j)?(j==l?1:3):(j==l?3:6);
    }
  }
  std::fill_n(out,6,0LL);
  for(int i=0;i<n;i++) {
    if(pair[i]>out[0]) out[0]=pair[i];
    if(tri[i]>out[1]) out[1]=tri[i];
    out[2]+=!tri[i]; out[3]+=int64_t(tri[i])*tri[i];
    out[4]+=pair[i]; out[5]+=tri[i];
  }
  return 0;
}
