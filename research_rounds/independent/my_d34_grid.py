import numpy as np
a=1/np.sqrt(128)
def rest(r,k,used):
    t=(256*r-used)/(r-k)
    return np.where(t>0,np.tanh(a*np.sqrt(np.maximum(t,0))),0)**(r-k)
for r in (17,19,20):
    P=np.tanh(16*a)**r
    u=np.arange(0,72.01,0.05)
    X,Y=np.meshgrid(u,u,indexing='ij'); x,y=np.tanh(a*X),np.tanh(a*Y)
    f2=np.max(np.abs([x*y-(1+x)*(1+y)/4,x*y+(1+x)*(1-y)/4,x*y+(1-x)*(1+y)/4,x*y-(1-x)*(1-y)/4]),axis=0)*rest(r,2,X**2+Y**2)
    u3=np.arange(0,40.01,0.1)
    X,Y,Z=np.meshgrid(u3,u3,u3,indexing='ij'); x,y,z=np.tanh(a*X),np.tanh(a*Y),np.tanh(a*Z)
    f3=np.max(np.abs([(3*x*y*z-x-y-z)/4,(3*x*y*z-x+y+z)/4,(3*x*y*z+x-y+z)/4,(3*x*y*z+x+y-z)/4]),axis=0)*rest(r,3,X**2+Y**2+Z**2)
    print(r,'D3~',f2.max(),f2.max()/P,'D4~',f3.max(),f3.max()/P)
