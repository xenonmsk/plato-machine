"""Instrumented local physical Taylor flow with optional Levi-Civita windows."""
import ctypes as ct
import functools, hashlib, json, math, os, subprocess, sys
from pathlib import Path
import numpy as np
from trisolaris import seeds
from trisolaris._native import ConvergenceError

import tempfile,shlex,argparse
from dataclasses import replace,dataclass
from scipy.sparse.linalg import splu
from trisolaris.seeds import _estimate,_retry_screen
W=Path(__file__).resolve().parent
SOURCE='b0f09619ec1be58cba165fc3018f6f616d5842271a32c5d9325639efad86d442'
def verify(path,digest):
    b=path.read_bytes()
    if hashlib.sha256(b).hexdigest()!=digest:raise ValueError(path)
    return b
def replace_once(s,a,b):
    if s.count(a)!=1:raise ValueError(a)
    return s.replace(a,b)

@functools.lru_cache(None)
def compile_mode(mode):
    src=verify(Path(seeds.__file__).with_name('_flight.cpp'),SOURCE).decode().split('bool integrate(')[0]
    src=replace_once(src,'double& h, State& end)', 'double& h, State& end, Jet& local)')
    src=replace_once(src,'end = step.evaluate(time);','local=time; end = step.evaluate(time);')
    # Fill unused detail slots only after a failed root localization.
    src=replace_once(src,'State& end, Jet& local)', 'State& end, Jet& local, double* detail)')
    src=replace_once(src,'if (!(double(slope) < -1e-12)) return false;',"""
        if (!(double(slope) < -1e-12)) {
            detail[0]=16; detail[1]=detail[2]=double(slope);
            return false;
        }""")
    src=replace_once(src,'if (!(slope < -1e-12)) return false;',"""
        if (!(slope < -1e-12)) {
            auto point=step.evaluate(lo);
            double physical=0;
            for(int k=4;k<8;k++)
                physical+=(point[k].value*2+point[k^2].value)*point[k].value;
            for(int k=0;k<3;k++)physical-=1./std::sqrt(distance2(point,k));
            detail[0]=(slope==0 && physical< -1.e-12)?17:16;
            detail[1]=slope;detail[2]=physical;
            return false;
        }""")
    src=replace_once(src,'if (!(double(time.value) > 0 && double(time.value) <= h)) return false;',
                  'if (!(double(time.value) > 0 && double(time.value) <= h)) {detail[0]=18;return false;}')
    flags=['-std=c++17','-O3','-fPIC','-fno-fast-math','-ffp-contract=off']
    if mode!='binary':flags+=['-DCOMPENSATED']
    if mode=='sample':flags+=['-DSAMPLES_ONLY']
    if mode=='warm':
        # Same substitution as in 68116ef8 atlas/reproduction/reproduce.py
        for a,b in [('    Real grad[inputs]{};', '    double grad[inputs]{};'),
             ('result.grad[i] = grad[i] * c;', 'result.grad[i] = grad[i] * double(c);'),
             ('result.grad[i] = value * b.grad[i] + grad[i] * b.value;',
              'result.grad[i] = double(value) * b.grad[i] + grad[i] * double(b.value);'),
             ('result.grad[i] = -grad[i] * result.value * result.value;',
              'result.grad[i] = -grad[i] * double(result.value) * double(result.value);'),
             ('result.grad[i] = grad[i] / (result.value * 2);',
              'result.grad[i] = grad[i] / (double(result.value) * 2);')]:
            if a not in src: raise ValueError(a)
            src=src.replace(a,b)
    if mode not in ('warm','full','sample','binary'):raise ValueError(mode)
    src+='\n'+(W/'lc.hpp').read_text()+'\n'+(W/'flight.hpp').read_text()
    flags+=['-dynamiclib' if sys.platform=='darwin' else '-shared']
    compiler=os.environ.get('CXX','c++')
    with tempfile.TemporaryDirectory() as location:
        folder=Path(location)
        (folder/'kernel.cpp').write_text(src)
        subprocess.run([*shlex.split(compiler),*flags,str(folder/'kernel.cpp'),'-o',
            str(folder/'kernel.so')],check=True)
        f=ct.CDLL(str(folder/'kernel.so')).traced
    i,p,d=ct.c_int,ct.c_void_p,ct.c_double
    f.argtypes=[i,p,p,d,d,p,i,p,d,d]
    f.restype=i
    return f

REASONS=['ok','window_end','step_floor','root_localization','event_late',
         'word_capacity','step_count','velocity_branch','step_above_target',
         'nonfinite_step_or_state','nonfinite_result','lc_step','lc_region',
         'lc_clock','lc_unresolved_periapsis','lc_step_count','unresolved_slope','slope_cancellation','root_outside_step']
class FlightError(ConvergenceError):
    def __init__(self,info):
        self.info=info
        super().__init__(info['reason'])
def flights(seed,nodes,mode='warm',threshold=.12,factor=1.):
    if not 0<=threshold<=.17 or not 0<factor<=1:raise ValueError('unsafe step scale')
    nodes=np.require(nodes,dtype=np.float64,requirements=['C','A'])
    if nodes.ndim!=2 or nodes.shape[1]!=4 or not np.isfinite(nodes).all():raise ValueError('nodes')
    m=len(nodes)
    y=np.empty((m,2,32))
    labels=np.zeros((m,2),dtype='S256')
    trace=np.zeros((m,2,33))
    f=compile_mode(mode)
    code=f(m,nodes.ctypes.data,y.ctypes.data,seed.energy,seed.quarter,labels.ctypes.data,256,
           trace.ctypes.data,threshold,factor)
    if code:
        j,leg=divmod(code//100-1,2)
        a=trace[j,leg]
        info=dict(reason=REASONS[code%100],node=j,leg=leg,steps=int(a[1]),time=float(a[2]),
                  lc_arcs=int(a[7]))
        def number(z):return float(z) if np.isfinite(z) else None
        if code%100!=7:
            info.update(last_h=number(a[3]),min_r=number(a[4]),omitted_body=int(a[5])+1,
                        closest_t=number(a[6]))
            q=a[20:24].reshape(2,2);v=a[24:28].reshape(2,2)
            def triple(z):
                u,w=z
                return [[number(t)for t in row]for row in [u,w,-u-w]]
            if a[28]>0:
                info['last_cartesian']=dict(positions=triple(q),velocities=triple(v),
                    distance=number(a[28]),pair=[k+1 for k in range(3)if k!=int(a[29])])
            if code%100 in (16,17):
                info.update(tested_slope=number(a[31]),physical_slope=number(a[32]))
        raise FlightError(info)
    return y,labels,trace

# The optional parent screen follows the same retries and harmonic tests as
# Trisolaris 68116ef8. The installed _Seed class is never modified.
@dataclass(frozen=True)
class _Seed(seeds._Seed):
    threshold: float = .12
    def flights(self,x,samples_only=False):
        mode='binary' if not self.compensated else 'sample' if samples_only else 'full'
        return flights(self,x,mode,self.threshold)[0:2]

def _prepare_lc(vx, vy, period, workers, threshold):
    energy = 3 * (vx * vx + vy * vy) - 2.5
    seed = _Seed(np.array([-1.0, 1.0, vx, vy]), energy, period / 4, workers, threshold=threshold)
    ts = period * (-energy) ** 1.5
    if not math.isfinite(ts) or ts <= 0:
        raise ValueError("Invalid scale-invariant period.")
    for compensated in (False, True):
        seed = replace(seed, compensated=compensated)
        diagnostics = dict(energy=energy, Ts=ts, compensated=compensated)
        flights = None
        try:
            with np.errstate(all="raise"):
                flights, words = seed.flights(seed.base[None, :])
                predictor = _estimate(seed, diagnostics, flights, words)
        except (ConvergenceError, np.linalg.LinAlgError, ArithmeticError) as exc:
            # A near-unit pair with an unreliable reciprocal, phase or graph
            # warrants recomputation from the initial conditions. Apply all
            # gates afresh, including the quarter-period and spectrum tests.
            if not compensated and flights is not None and _retry_screen(flights, diagnostics):
                continue
            if isinstance(exc,FlightError):raise
            return None, dict(diagnostics, eligible=False, reasons=[str(exc)])
        return predictor, dict(diagnostics, eligible=True, reasons=[])


def require(condition,what):
    if not condition:raise ConvergenceError(what)

def one(model,analysis,row,m,k,sign,th,check=lambda:None,history=None,guess=None):
    if history is None: history=[]
    if not (m>=3 and 0<k<m and math.gcd(m,k)==1 and sign in (1,-1)):raise ValueError('phase')
    seed=model.seed
    base=model.guess(m,k,sign)
    X=base if guess is None else guess
    mode='warm'
    word=analysis['quarter_syzygy'].encode('ascii')
    for j in range(1,18):
        check()
        y,labels,z=flights(seed,X,mode,th)
        check()
        f,A=seeds._system(y)
        shift=splu(A).solve(f).reshape(-1,4)
        error=float(np.max(abs(f)))
        delta=float(np.max(abs(shift)))
        amp=float(np.max(abs(X-seed.base)))
        relative=float(np.linalg.norm(X-base)/np.linalg.norm(base-seed.base))
        require(math.isfinite(error) and math.isfinite(delta),'nonfinite Newton')
        history.append(dict(mode=mode,error=error,step=delta,min_r=float(y[:,:,21].min()),ratio=relative,
            arcs=int(z[:,:,7].sum()),steps=int(z[:,:,8].sum()),physical_steps=int(y[:,:,23].sum()-z[:,:,7].sum()),
            altered_words=int((labels!=word).sum()),D=float(np.max(abs(z[:,:,13]))),max_drift=float(np.max(abs(z[:,:,15])))))
        require(amp>1e-6 and delta<min(.15,2*amp),'outside local branch')
        if delta<1e-8 and error<2e-9:
            if mode!='full':
                mode='full';continue
            require(relative<.5,'relative template error')
            first,last,stats=seeds._stitch(y)
            T=2*math.fsum(y[:,:,20].ravel())
            Ts=T*(-seed.energy)**1.5
            require(120<Ts<=4096,'scaled period')
            vx,vy,P=map(float,(*seed.base[2:],4*seed.quarter))
            stats.update(system=error,newton_step=delta,iterations=j,compensated=True,
                relative_template_error=relative,theta=model.theta,beta=model.beta,
                numerical_word_changes=int((labels!=word).sum()),threshold=th)
            return dict(status='numerical',id=f'{row}_{m}_{k}_{sign}',m=m,ell=k,sign=sign,k=k/2,
                masses=[1,1,1],energy=repr(seed.energy),q0=seeds._pack(first),q_stop=seeds._pack(last),
                velocities_at_both=[[0,0]]*3,T=repr(T),Ts=repr(Ts),seed=dict(vx=vx,vy=vy,T=P),
                arcs=np.column_stack((X,y[:,:,20])).tolist(),syzygy=seeds._word(labels),diagnostics=stats)
        X=X-shift
        if j>=10:mode='full'
    raise ConvergenceError('Newton limit')

def dump(obj):
    return json.dumps(obj,sort_keys=True,allow_nan=False,separators=(',',':'))


def generate_from_seed(record,m,ell,*,sign=1,regularize_parent=False,ordinary=False):
    """One numerical shooting candidate. No stored rows or daughter coordinates."""
    if any(type(v) is not int for v in (m,ell,sign)) or not (3<=m<=seeds.MAX_NODES and
       0<ell<m and math.gcd(m,ell)==1 and sign in (-1,1)):
        raise ValueError('expected coprime 0 < ell < m, m >= 3 and sign plus or minus one')
    if ordinary and regularize_parent:raise ValueError('ordinary with LC parent')
    raw=seeds._read(record)
    verify(Path(seeds.__file__),'64fdf6bfd5cf6157f64640bd03485a6695cedfe0fe2a519a9618ebb4bf785baf')
    verify(Path(seeds.__file__).with_name('generator.py'),'b953390d02e2c3a80f7e2714057743e6bc5869f3058b9fba5f088727b0ed5570')
    prepared,analysis=_prepare_lc(*raw,1,.12 if regularize_parent else 0.)
    if prepared is None:raise ConvergenceError(analysis['reasons'][0])
    return one(prepared,analysis,str(record.get('id','seed')),m,ell,sign,0 if ordinary else .12)

if __name__=='__main__':
    p=argparse.ArgumentParser(description='Generate one numerical Euler shooting candidate.')
    p.add_argument('input',type=Path,help='JSON with vx, vy, T, optional id and masses')
    p.add_argument('m',type=int)
    p.add_argument('ell',type=int)
    p.add_argument('--sign',type=int,choices=[-1,1],default=1)
    mode=p.add_mutually_exclusive_group()
    mode.add_argument('--regularize-parent',action='store_true')
    mode.add_argument('--ordinary',action='store_true')
    a=p.parse_args()
    try:
        value=generate_from_seed(json.loads(a.input.read_bytes()),a.m,a.ell,sign=a.sign,
            regularize_parent=a.regularize_parent,ordinary=a.ordinary)
    except FlightError as exc:
        print(dump(exc.info),file=sys.stderr)
        raise SystemExit(2)
    except (ValueError,ArithmeticError,RuntimeError) as exc:
        print(dump(dict(reason=str(exc))),file=sys.stderr)
        raise SystemExit(2)
    print(dump(value))
