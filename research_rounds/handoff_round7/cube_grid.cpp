#include <iostream>
#include <vector>
#include <cmath>
#include <algorithm>
#include <iomanip>
int main(){int n;std::cin>>n;std::vector<double> v(n),e(n);for(int i=0;i<n;i++) std::cin>>v[i]>>e[i]; double m2=0,m3=0;int i2=0,j2=0,i3=0,j3=0,k3=0;
for(int i=0;i<n;i++)for(int j=i;j<n;j++){
 double x=v[i],y=v[j],xy=x*y, w=e[i]*e[j]; double b=std::max({std::abs(xy-(1+x)*(1+y)/4),std::abs(xy+(1+x)*(1-y)/4),std::abs(xy+(1-x)*(1+y)/4),std::abs(xy-(1-x)*(1-y)/4)})*w;
 if(b>m2){m2=b;i2=i;j2=j;}
 for(int k=j;k<n;k++) {double z=v[k], a=3*xy*z;double s=std::max({std::abs(a-x-y-z),std::abs(a-x+y+z),std::abs(a+x-y+z),std::abs(a+x+y-z)})*w*e[k]/4; if(s>m3){m3=s;i3=i;j3=j;k3=k;}}
} std::cout<<std::setprecision(17)<<m2<<" "<<i2<<" "<<j2<<"\n"<<m3<<" "<<i3<<" "<<j3<<" "<<k3<<"\n";}
