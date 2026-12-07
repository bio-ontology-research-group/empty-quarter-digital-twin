import numpy as np
from scipy.linalg import solve_banded

def step(t,top0,top1,bottom0,bottom1,theta,dz,dt,scale=1.):
    dz=np.asarray(dz);theta=np.asarray(theta);t=np.asarray(t)
    lam=scale*(.25+1.75*np.clip(theta/.4,0,1)**.5)
    cap=(1.3e6+4.18e6*theta)*dz
    g=1/(dz[:-1]/(2*lam[:-1])+dz[1:]/(2*lam[1:]))
    gt=2*lam[0]/dz[0];gb=2*lam[-1]/dz[-1]
    diag=np.r_[gt,g]+np.r_[g,gb]
    rhs=(cap/dt-diag/2)*t;rhs[1:]+=g/2*t[:-1];rhs[:-1]+=g/2*t[1:]
    rhs[0]+=gt*(top0+top1)/2;rhs[-1]+=gb*(bottom0+bottom1)/2
    ab=np.zeros((3,len(dz)));ab[1]=cap/dt+diag/2;ab[0,1:]=-g/2;ab[2,:-1]=-g/2
    return solve_banded((1,1),ab,rhs,check_finite=False)

def local_uptake(c,d,k,dz):
    """Exact per-layer loss from the same impedance recurrence as canonical stack_flux."""
    d=np.asarray(d);k=np.asarray(k);dz=np.asarray(dz);n=len(d)
    yin=np.zeros(n+1)
    for j in range(n-1,-1,-1):
        if d[j]<=0:yin[j]=0
        elif k[j]<=0:yin[j]=1/(dz[j]/d[j]+1/yin[j+1]) if yin[j+1]>0 else 0
        else:
            y=np.sqrt(d[j]*k[j]);t=np.tanh(dz[j]*np.sqrt(k[j]/d[j]))
            yin[j]=y*(yin[j+1]+y*t)/(y+yin[j+1]*t)
    loss=np.zeros(n)
    for j in range(n):
        if d[j]<=0:c=0;continue
        if k[j]<=0:bottom=c/(1+yin[j+1]*dz[j]/d[j])
        else:
            y=np.sqrt(d[j]*k[j]);x=dz[j]*np.sqrt(k[j]/d[j])
            bottom=c/(np.cosh(x)+yin[j+1]/y*np.sinh(x)) if x<700 else 0
        loss[j]=max(0,c*yin[j]-bottom*yin[j+1]);c=bottom
    return loss
