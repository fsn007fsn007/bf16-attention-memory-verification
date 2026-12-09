#include <bits/stdc++.h>
using namespace std;
using U=unsigned long long; using LD=long double;
int main(){vector<int>P;for(int p=119;p<=127;p++)for(int f=0;f<128;f++)P.push_back((128+f)<<(p-119));int M=P.back(),B=31487,n=P.size(),margin=256; vector<int> lo(300000),hi(300000);for(int v=0;v<(int)lo.size();v++){lo[v]=lower_bound(P.begin(),P.end(),v)-P.begin();hi[v]=upper_bound(P.begin(),P.end(),v)-P.begin();}
 LD T=1048576,A3=8.L*128*127*126/6,A4=16.L*128*127*126*125/24;vector<LD> w3(n+1),w4(n+1);for(int i=0;i<=n;i++){w3[i]=powl((2.L*(B+i)+1)/65279.L,125);w4[i]=powl((2.L*(B+i)+1)/65279.L,124);}
 LD best=-1e10;int best3=0,best4=0,bestN3=0;vector<U> bestH3,bestH4;
 auto run=[&](int S3,int S4){vector<U>H3(n+1,0),H4(n+1,0);
 // three-hot: all other 3-support score <= S3-margin; all 4-support scores <= S4-margin
 for(int i=0;i<n;i++){int x=P[i];for(int j=0;j<=i;j++){int y=P[j],r=S3-x-y,cap0=r-margin;if(cap0<128)break;int l=lo[r],h=min(j,hi[max(0,S4-margin-128-x-y)]-1);for(int k=l;k<=h;k++){int z=P[k],cap=min(cap0,S4-margin-x-y-z);if(cap<128)continue;int perm=(i==j&&j==k)?1:(i==j||j==k)?3:6;H3[hi[cap]]+=perm;}}}
 // four-hot: all 3-support scores <= S3-margin; all other 4-support <= S4-margin
 for(int i=0;i<n;i++){int x=P[i];for(int j=0;j<=i;j++){int y=P[j],r=S4-x-y;if(r<=0)break;int upper=min(r-margin-128,S3-margin-x-y);if(upper<128)break;int l=lo[(r+1)/2],h=min(j,hi[upper]-1);for(int k=l;k<=h;k++){int z=P[k],cap=r-z-margin;int m=k-lo[r-z]+1;if(m<=0)continue;int perm=(i==j&&j==k)?4:(i==j||j==k)?12:24;int rz=j==k?(i==j?3:2):1;H4[hi[cap]]+=(U)(perm*(m-1)+perm/(rz+1));}}}
 LD k3=0,k4=0;for(int k=0;k<=n;k++){k3+=H3[k]*w3[k];k4+=H4[k]*w4[k];}if(k3==0||k4==0)return;k3=log2l(k3)+125*log2l(65279.L);k4=log2l(k4)+124*log2l(65279.L);
 // choose integer n3,n4 by marginal log((A3-n3)/(n3+1))*K3 vs (A4-n4+1)/n4*K4
 int l=0,h=T;while(l<h){int m=(l+h)/2;LD n3=m,n4=T-n3;LD delta=k3-k4+log2l((A3-n3)/(n3+1))+log2l(n4/(A4-n4+1));if(delta>=0)l=m+1;else h=m;}int N3=l,N4=T-l;LD r3=(lgammal(A3+1)-lgammal(N3+1)-lgammal(A3-N3+1))/logl(2);LD r4=(lgammal(A4+1)-lgammal(N4+1)-lgammal(A4-N4+1))/logl(2);LD rate=(r3+r4+N3*k3+N4*k4)/T;
 if(rate>best){best=rate;best3=S3;best4=S4;bestN3=N3;bestH3=H3;bestH4=H4;cout<<"best "<<S3<<" "<<S4<<" n3 "<<N3<<" rate "<<setprecision(15)<<rate<<endl;}};
 for(int S3=55000;S3<=110000;S3+=5000)for(int S4=S3+4000;S4<=S3*4/3;S4+=3000)run(S3,S4);
 int s3=best3,s4=best4;for(int S3=s3-4000;S3<=s3+4000;S3+=1000)for(int S4=s4-4000;S4<=s4+4000;S4+=1000)if(S4>S3&&S4<=S3*4/3)run(S3,S4);
 cout<<"FINAL "<<best3<<" "<<best4<<" "<<bestN3<<" "<<setprecision(17)<<best<<endl;ofstream f("/mnt/data/B3_3_round5_mix34_hist.txt");f<<best3<<" "<<best4<<" "<<bestN3<<"\n";for(int k=0;k<=n;k++)if(bestH3[k]||bestH4[k])f<<2*(B+k)+1<<" "<<bestH3[k]<<" "<<bestH4[k]<<"\n";
}
