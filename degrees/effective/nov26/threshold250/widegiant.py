from math import sqrt,exp,expm1,log
a0=.948
def constants(L,W):
    m0,m1=sqrt(1-W),sqrt(1-L); H=23
    for _ in range(3):
        k=m0-2.5/H
        U=m1*(1+(3/k**2+2*sqrt(W)/k**3+6*W/k**4)*W)/(1-W/k**2)
        small=0.0001
        U+=small
        if W<=.075:
            for _ in range(3):
                denom=1-(1/k**2+2*U/k**3)*W
                if denom>0:
                    kappa=(2*U**2/k**3+small)/denom
                    U=min(U,m1+kappa*W+small)
            kappa=(2*U**2/k**3+small)/(1-(1/k**2+2*U/k**3)*W)
        H=max(H,249/2/(U+W/(a0*m0)))
    d=sqrt(1-8/(a0*H));z=m1/(a0*d);zr=sqrt(W)/(a0*d)
    fs=min(u*(1-u/(a0*H*d))/(1+z*u)**2 for u in [.5,5])/1.024
    pk=min((1+(m0-1/H)*u/1.024)/(1+zr*u) for u in [.5,5])
    generic=.68*(-expm1(-4*fs))/4*pk*L
    if W>.075: return H,U,generic,2/(a0*H)
    A=H*a0; gR=1/A+kappa*W+small;gQ=2*m0-3/H-kappa*W-small
    c=(m1+sqrt(W))/a0;alpha=W/(2*a0**2*(1-8*.502/H))
    J=(2-(2+c)*exp(-c))/c**3-alpha*(.2+6/c**4)-exp(-8*c)*(8*c+1)/c**2
    kap=2*(1-8/A)/(2.003+sqrt(2*(2/H+kappa*W+small)))*J
    d=m0-1/H; beta=d-.502/H
    cost=2/A*((m1/(a0*gQ))/d**2+(1/beta**2+2.01/beta**3)*gR/gQ)
    return H,U,generic,2/A,kap*L,cost,kappa
