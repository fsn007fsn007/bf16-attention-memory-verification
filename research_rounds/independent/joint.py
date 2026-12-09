from mpmath import mp,log,mpf,ceil
mp.dps=60
den=117*233*97793+1
lN=117*log(29824,2)-log(den,2)  # log2 N up to ceil (N>=29824^117/den, so this is lower bound)
for T in (2**17,2**19,2**20):
    g=T//3
    b=g*(log(3,2)+3*lN+378*log(65279,2))
    print(T,g,int(ceil(b)),float(100*ceil(b)/(256*16*T)), float(g*log(3,2)), g+1<=25**4)
