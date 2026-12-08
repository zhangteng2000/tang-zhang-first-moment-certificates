"""Reuse a simplex basis between objectives; the interval dual remains the certificate."""
from outer_verify import I,np,Outer
from joint import Joint
from scipy.optimize._highspy import _core
from scipy.sparse import csr_matrix


class Program:
    def __init__(self,mat,b,E,f):
        h=self.handle=_core._Highs()
        h.setOptionValue('output_flag',False)
        h.setOptionValue('solver','simplex')
        h.setOptionValue('simplex_iteration_limit',30000)
        n=mat.shape[1];m=mat.shape[0]
        self.row_scale=1./np.maximum.reduce((np.ones(m),np.abs(b),np.max(np.abs(mat),axis=1)))
        self.row_scale=np.minimum(np.maximum(self.row_scale,np.finfo(float).tiny),1.)
        lo=np.r_[np.full(m,-np.inf),f];hi=np.r_[b*self.row_scale,f]
        A=csr_matrix(np.vstack([mat*self.row_scale[:,None],E]))
        empty=np.empty(0,dtype=np.int32);zero=np.zeros(n)
        h.addCols(n,zero,zero,np.full(n,np.inf),0,empty,empty,np.empty(0))
        h.addRows(len(lo),lo,hi,len(A.data),A.indptr,A.indices,A.data)
        self.cols=np.arange(n,dtype=np.int32);self.m=m

    def solve(self,c):
        h=self.handle
        h.setOptionValue('time_limit',float(h.getRunTime())+12.)
        h.changeColsCost(len(c),self.cols,np.asarray(c,dtype=np.float64))
        h.run()
        if h.getModelStatus()!=_core.HighsModelStatus.kOptimal:return None
        return h.getSolution()

    def dual(self,sol):
        return -np.asarray(sol.row_dual[:self.m])*self.row_scale if sol is not None else np.zeros(self.m)


def pair(obj):
    return hasattr(obj,'D') and (not hasattr(obj,'paired') or obj.paired)


def program(obj,k=0,slack=False):
    key=('warm',k,slack)
    if key in obj.lp:return obj.lp[key]
    if pair(obj):
        md=obj.model(k,slack);A,b,E,f=md['A_ub'],md['b_ub'],md['A_eq'],md['b_eq']
    else:
        A=obj.A if not k else np.hstack([obj.A,obj.A]);b=obj.b
        n=obj.A.shape[1];E=np.ones((1,n));f=[1.]
        if k:
            o=np.ones(n);z=np.zeros(n)
            E=np.vstack([np.r_[o,z],np.r_[z,o]]);f=[1-k/obj.nrep,k/obj.nrep]
        if slack:
            A=np.column_stack([A,-np.maximum(1.,np.abs(b))])
            E=np.column_stack([E,np.zeros(len(E))])
    obj.lp[key]=Program(A,b,E,f)
    return obj.lp[key]


def upper(obj,vals,k):
    h=program(obj,k);nq=len(vals)
    c=np.zeros(len(h.cols));c[:nq]=-np.asarray(vals)
    sol=h.solve(c)
    y=h.dual(sol)
    return obj.cost(vals,k,y) if pair(obj) else obj.proof_cost(vals,k,y)


def feasible_solution(obj):
    h=program(obj,0,True);c=np.zeros(len(h.cols));c[-1]=1.
    sol=h.solve(c)
    if sol is None:return False,None
    z=np.array(sol.col_value)
    if z[-1]<=1.e-12:return False,z[:-1]
    y=h.dual(sol);q=np.zeros(len(obj.r.l))
    ub=obj.cost(q,0,y) if pair(obj) else obj.proof_cost(q,0,y)
    return ub<0,z[:-1]


def install():
    Outer.upper_total=upper;Joint.upper_total=upper
    Outer.infeasible=lambda self:feasible_solution(self)[0]
    Joint.infeasible=lambda self:feasible_solution(self)[0]


if __name__=='__main__':
    from time import monotonic
    from corner import Corner
    from outward import decimal_box
    d=lambda x:decimal_box(x,x)
    params=(79,d(.65),I(1),d(2.21),d(.15),23,6)
    o=Corner(*params);tic=monotonic();print(o.verify(20),monotonic()-tic,flush=True)
    install();o=Corner(*params);tic=monotonic();print(o.verify(20),monotonic()-tic,flush=True)
