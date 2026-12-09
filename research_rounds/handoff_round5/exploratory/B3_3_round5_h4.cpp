#include <bits/stdc++.h>
using namespace std;
int main(){vector<int>P;for(int p=119;p<=127;p++)for(int f=0;f<128;f++)P.push_back((128+f)<<(p-119));int M=P.back(),B=31487,n=P.size(),margin=256; vector<int> lo(300000),hi(300000);for(int v=0;v<(int)lo.size();v++){lo[v]=lower_bound(P.begin(),P.end(),v)-P.begin();hi[v]=upper_bound(P.begin(),P.end(),v)-P.begin();}
 long double T=1048576,A=16.L*128*127*126*125/24;
 long double addr=(lgammal(A+1)-lgammal(T+1)-lgammal(A-T+1))/logl(2)/T;
 long double best=-1e10;int bestS=0;vector<unsigned long long> bestH;
 auto run=[&](int S){vector<unsigned long long>H(n+1,0);for(int i=0;i<n;i++){int x=P[i];for(int j=0;j<=i;j++){int y=P[j],r=S-x-y;if(r<=0)break;int l=lo[(r+1)/2],h=min(j,hi[max(0,r-margin-128)]-1);for(int k=l;k<=h;k++){int z=P[k],cap=r-z-margin;int m=k-lo[r-z]+1;if(m<=0)continue;int perm=(i==j&&j==k)?4:(i==j||j==k)?12:24;int rz=j==k?(i==j?3:2):1;H[hi[cap]]+=(unsigned long long)(perm*(m-1)+perm/(rz+1));}}}
 long double sum=0;for(int k=0;k<=n;k++)if(H[k])sum+=H[k]*powl((2.L*(B+k)+1)/65279.L,124);if(sum==0)return;long double rate=log2l(sum)+124*log2l(65279.L)+addr;if(rate>best){best=rate;bestS=S;bestH=H;cout<<"best S "<<S<<" keybits/token "<<setprecision(15)<<rate<<" addr "<<addr<<endl;}};
 for(int S=30000;S<=220000;S+=2000)run(S);int s0=bestS;for(int S=max(1000,s0-2000);S<=s0+2000;S+=64)run(S);
 cout<<"FINAL "<<bestS<<" "<<setprecision(17)<<best<<endl;ofstream f("/mnt/data/B3_3_round5_h4_hist.txt");f<<bestS<<"\n";for(int k=0;k<=n;k++)if(bestH[k])f<<2*(B+k)+1<<" "<<bestH[k]<<"\n";
}
