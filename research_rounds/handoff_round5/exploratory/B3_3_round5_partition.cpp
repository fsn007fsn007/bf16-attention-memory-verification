#include <bits/stdc++.h>
using namespace std;using U=unsigned long long;using LD=long double;
int main(){vector<int>P;for(int p=119;p<=127;p++)for(int f=0;f<128;f++)P.push_back((128+f)<<(p-119));int M=P.back(),B=31487,n=P.size(),margin=256; vector<int> lo(300000),hi(300000);for(int v=0;v<(int)lo.size();v++){lo[v]=lower_bound(P.begin(),P.end(),v)-P.begin();hi[v]=upper_bound(P.begin(),P.end(),v)-P.begin();}
 LD T=1048576;vector<vector<LD>> w(128,vector<LD>(n+1));for(int a=0;a<128;a++)for(int k=0;k<=n;k++)w[a][k]=powl((2.L*(B+k)+1)/65279.L,a);
 vector<LD> addr(128,-1e10);for(int a=1;a<127;a++){int b=128-a;LD A=8.L*a*b*(b-1)/2;if(A>=T)addr[a]=(lgammal(A+1)-lgammal(T+1)-lgammal(A-T+1))/logl(2)/T;}
 LD best=-1e10;int bestS=0,bestA=0;vector<U>bestH;
 auto run=[&](int S){vector<U>H((n+1)*(n+1),0);for(int i=0;i<n;i++){int x=P[i];for(int j=0;j<n;j++){int y=P[j],r=S-x-y,capB=r-margin;if(capB<128)break;int l=lo[r],h=min(j,hi[max(0,S-margin-128-y)]-1),rb=hi[capB];for(int k=l;k<=h;k++){int z=P[k],ca=S-margin-y-z;H[hi[ca]*(n+1)+rb]+=1+(j!=k);}}}
 vector<tuple<int,int,U>> nz;for(int ra=0;ra<=n;ra++)for(int rb=0;rb<=n;rb++)if(H[ra*(n+1)+rb])nz.emplace_back(ra,rb,H[ra*(n+1)+rb]);
 for(int a=1;a<127;a++)if(addr[a]>-1e9){int b=128-a;LD sum=0;for(auto [ra,rb,h]:nz)sum+=h*w[a-1][ra]*w[b-2][rb];if(sum==0)continue;LD rate=log2l(sum)+125*log2l(65279.L)+addr[a];if(rate>best){best=rate;bestS=S;bestA=a;bestH=H;cout<<"best "<<S<<" a "<<a<<" rate "<<setprecision(15)<<rate<<endl;}}};
 for(int S=30000;S<=180000;S+=2000)run(S);int s0=bestS;for(int S=max(1000,s0-2000);S<=s0+2000;S+=64)run(S);
 cout<<"FINAL "<<bestS<<" "<<bestA<<" "<<setprecision(17)<<best<<endl;ofstream f("/mnt/data/B3_3_round5_partition_hist.txt");f<<bestS<<" "<<bestA<<"\n";for(int ra=0;ra<=n;ra++)for(int rb=0;rb<=n;rb++)if(bestH[ra*(n+1)+rb])f<<2*(B+ra)+1<<" "<<2*(B+rb)+1<<" "<<bestH[ra*(n+1)+rb]<<"\n";
}
