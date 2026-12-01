"""Nonisothermal balances, tabulated rates, and calibrated chart readings."""
from bisect import bisect_left
import math
import re
import unicodedata

from 数值工具 import NUMBER, TIME, TIME_IN_SECONDS, normalize_numeric_text
from 确定性求解 import Solution, fields, number, require
from 草稿校核 import normalized_units, quantity_product, unit_basis

GAS_CONSTANT = 8.31446261815324


def arrhenius(p):
    require(p['kref'] > 0 and p['tref'] > 0 and p['ea'] >= 0,
            '参考温度 tref 及 kref 应为正，本解要求 Ea 非负。温度用 K，Ea 用 J/mol。')
    base = math.log(p['kref'])
    activation = p['ea']/GAS_CONSTANT

    def log_k(temperature):
        require(temperature > 0, '计算温度非正，请检查能量基准和温区。')
        return base + activation*(1/p['tref']-1/temperature)
    return log_k


def integrate_refined(integrand, lower, upper):
    def simpson(n):
        step = (upper-lower)/n
        return step/3*(integrand(lower)+integrand(upper)
                       +math.fsum((4 if j%2 else 2)*integrand(lower+j*step) for j in range(1,n)))

    old = simpson(32)
    for refinement in range(6, 16):
        result = simpson(2**refinement)
        error = abs(result-old)/15
        if error <= 2e-9*max(abs(result), 1e-5):
            return result,error
        old = result
    raise ValueError('加密积分后未收敛，请核对 k(T) 与有效温区。')


def batch_time(data):
    p = fields(data, 't0 cv0 cvp kref tref ea x', 'du0 dh0 dnu lo hi')
    require(p['t0'] > 0 and p['cv0'] > 0 and p['cvp'] > 0 and 0 <= p['x'] < 1,
            'T₀ 和两种热容应为正，且目标转化率需在 [0,1) 内。')
    require(('du0' in p and not {'dh0','dnu'}.intersection(p))
            or ('du0' not in p and {'dh0','dnu'} <= p.keys()),
            '请给定 du0，或同时给定 dh0 与气体计量增量 dnu。热效应按每摩尔 A 转化计。')
    du = p['du0'] if 'du0' in p else p['dh0']-p['dnu']*GAS_CONSTANT*p['t0']
    energy_basis = ('直接使用 ΔU₀。' if 'du0' in p else '先按 ΔU₀=ΔH₀−Δν_gRT₀ 换算。')
    if 'lo' in p or 'hi' in p:
        require('lo' in p and 'hi' in p and 0 < p['lo'] < p['hi'],
                'Arrhenius 拟合温区请填写正的 lo 与 hi 且 lo<hi。')

    def temp(x):
        capacity = (1-x)*p['cv0']+x*p['cvp']
        return p['t0']-du*x/capacity

    target = temp(p['x'])
    log_k = arrhenius(p)
    log_k(target)
    end = -math.log1p(-p['x'])
    # Integrate dt/dz in z=-ln(1-X). Refinement checks the time independently of output rounding.
    def integrand(z):
        return math.exp(-log_k(temp(-math.expm1(-z))))

    time,err = integrate_refined(integrand,0,end)

    note = ('纯 A 初装、理想气体、等容绝热、单一不可逆一级，定热容。'
            +energy_basis+'cvp 为每摩尔 A 转化生成的气相产物合计定容热容。'
            'T=T₀−ΔU₀X/[(1−X)cv0+X·cvp]；按 t=∫dX/[k(T)(1−X)] 积分，已比较加密结果。')
    if 'lo' in p and (min(target,p['t0']) < p['lo'] or max(target,p['t0']) > p['hi']):
        note += '部分温度超出所给拟合区间，时长依赖 Arrhenius 外推。'
    return Solution({'t':time,'temperature':target,'du':du,'integral_error':err},note,
                    '[R-HEAT] 作业答案补充.pdf PDF 第 4–5 页；手册非等温例题')


def bath_temperature(p, transfer):
    require(p['t0']>0 and p[transfer]>=0,'入口温度须为正，传热系数形式须非负。')
    tc=p.get('tc',p['t0'])
    require((p[transfer]==0 or 'tc' in p) and tc>0,
            '有换热时须给定正的恒定介质温度 tc，单位 K。')
    return tc


def hot_pfr(data):
    p=fields(data,'t0 theta h tau kref tref ea','tc')
    tc=bath_temperature(p,'h')
    require(p['tau']>=0,'空时 τ 必须非负。')
    log_k=arrhenius(p)
    theta,h,t_end=p['theta'],p['h'],p['tau']

    def temperature(state):
        z,heat=state
        return p['t0']+theta*(-math.expm1(-z))+heat

    def field(state):
        temp=temperature(state)
        return math.exp(log_k(temp)),h*(tc-temp)

    def advance(state,step):
        a=field(state)
        b=field(tuple(u+step*v/2 for u,v in zip(state,a)))
        c=field(tuple(u+step*v/2 for u,v in zip(state,b)))
        d=field(tuple(u+step*v for u,v in zip(state,c)))
        return tuple(w+step*(i+2*j+2*k+l)/6 for w,i,j,k,l in zip(state,a,b,c,d))

    state=(0.0,0.0)
    done=0.0
    step=t_end/16
    for _ in range(20000):
        if done>=t_end:
            break
        step=min(t_end-done,step)
        require(step>0 and done+step>done,'积分步长过小，当前条件下不能可靠求解。')
        try:
            whole=advance(state,step)
            halves=advance(advance(state,step/2),step/2)
            relative=max(abs(a-b)/(2e-9*max(1,abs(b))) for a,b in zip(whole,halves))
        except (OverflowError,ValueError):
            relative=math.inf
        if relative<=1:
            done+=step
            state=halves
            step*=2 if relative<0.07 else 1
        else:
            step*=0.5
    else:
        raise ValueError('步长缩小后仍无法在当前范围稳健联立，请检查参数和温区。')

    x=-math.expm1(-state[0])
    target=temperature(state)
    require(0<=x<=1 and target>0,'联立后的浓度或温度未通过物理范围检查。')
    note=('恒密度稳态平推流、不可逆一级、定热容、定反应焓、恒定介质温度。'
          'θ=−ΔH·C_A0/Cp_vol（K），h=Ua/Cp_vol（min⁻¹）。'
          '联立 dX/dτ=k(T)(1−X)，dT/dτ=θ·dX/dτ+h(T_c−T)，并用整步和两个半步检查积分误差。')
    return Solution(dict(x=x,temperature=target,heat_over_capacity=state[1]),note,
                    '[R-COUPLED] 反应工程5.1.pdf PDF 第 12–14 页')


def cstr_temperatures(p):
    tc=bath_temperature(p,'beta')
    require(p['tau']>0,'稳态全混釜空时 τ 必须为正。')
    multiplier=1/(1+p['beta'])
    return p['t0']*multiplier+tc*(p['beta']*multiplier),p['theta']*multiplier


def hot_cstr(data,check_only=False):
    common='t0 theta beta tau'
    optional='tc temperature' if check_only else 'tc'
    model_fields='k x' if check_only else 'kref tref ea'
    p=fields(data,common+' '+model_fields,optional)
    intercept,slope=cstr_temperatures(p)
    tau=p['tau']
    model='恒密度稳态全混、不可逆一级、定热容与反应焓。T=(T₀+θX+βT_c)/(1+β)，X=τk(T)(1−X)。'
    source='[R-COUPLED] 反应工程5.1.pdf PDF 第 9、11 页'
    if check_only:
        x,k=p['x'],p['k']
        require(0<=x<1 and k>0,'候选 X 须在 [0,1) 内，k 必须为候选温度下的正值。')
        required_temperature=intercept+slope*x
        target=p.get('temperature',required_temperature)
        require(min(target,required_temperature)>0,'候选温度非正，请复核热量基准。')
        rhs=tau*k*(1-x)
        mass_residual=x-rhs
        mass_ok=abs(mass_residual)<=1e-7*max(x,rhs,1e-2)
        # Residual of (T−T₀)+β(T−T_c)−θX, on the specified temperature.
        energy_residual=(1+p['beta'])*(target-required_temperature)
        energy_ok=abs(energy_residual)<=1e-7*max(1,abs(target-p['t0']),abs(p['theta']*x))
        values=dict(temperature=target,mass_residual=mass_residual,energy_residual=energy_residual,
                    steady=int(mass_ok and energy_ok))
        checks='物料衡算'+('闭合' if mass_ok else '不闭合')+'，热量衡算'+('闭合。' if energy_ok else '不闭合。')
        if 'temperature' in p:
            values['temperature_required']=required_temperature
            checks='按题给 T 和该温度的 k 回代两式，热量残差单位为 K。'+checks
        else:
            checks='先由转化率和热量衡算得到 T，再用该温度的 k 检验物料衡算。'+checks
        if not mass_ok:
            checks+='给定的 k(T) 下候选态不满足物料衡算。'
        return Solution(values,model+checks,source)

    log_k=arrhenius(p)
    require(intercept>0 and intercept+slope>0,'热量线进入非正绝对温区，请先核对假设。')

    def mismatch(x):
        if x<=0:
            return -math.inf
        if x>=1:
            return math.inf
        return math.log(x)-math.log1p(-x)-math.log(tau)-log_k(intercept+slope*x)

    # The derivative of mismatch has the sign of a quadratic. Split into monotone intervals.
    turning=[]
    if slope>0 and p['ea']>0:
        heat=slope*p['ea']/GAS_CONSTANT
        a=slope*slope+heat
        b=2*intercept*slope-heat
        c=intercept*intercept
        discriminant=b*b-4*a*c
        if discriminant>=0:
            q=-(b+math.copysign(math.sqrt(discriminant),b))/2
            turning=sorted({root for root in (q/a,c/q) if 0<root<1})
    brackets=[0,*turning,1]
    near_fold=[x for x in turning if abs(mismatch(x))<2e-11]
    roots=near_fold.copy()
    for lo,hi in zip(brackets,brackets[1:]):
        low=mismatch(lo)
        high=mismatch(hi)
        if abs(low)<2e-11 or abs(high)<2e-11 or (low<0)==(high<0):
            continue
        for _ in range(125):
            mid=(lo+hi)/2
            if mid==lo or mid==hi:
                break
            if (mismatch(mid)<0)==(low<0):
                lo=mid
            else:
                hi=mid
        roots.append(min((lo,hi),key=lambda v: abs(mismatch(v))))
    require(bool(roots) and all(abs(mismatch(x))<5e-7 for x in roots),
            '不能以当前精度确认稳态根。请检查参数量级或极近的分岔点。')
    values={'roots':len(roots)}
    for index,x in enumerate(sorted(roots),1):
        target=intercept+slope*x
        values.update({f'x_{index}':x, f'temp_{index}':target,
                       f'mass_residual_{index}':x-math.exp(math.log(tau)+log_k(target)+math.log1p(-x))})
    note='按单调区间查找稳态根并回代物料与热量线。多根时须结合题设工况选支，动态稳定性需另判。'
    if near_fold:
        note+='有稳态接近切点，分支数量对输入取整敏感。'
    return Solution(values,model+note,source)


def cstr_stability(data):
    p=fields(data,'tau x k dkdt theta beta')
    tau,x,k,slope,theta,beta=(p[key] for key in ('tau','x','k','dkdt','theta','beta'))
    require(tau>0 and k>0 and 0<=x<1 and beta>=0,
            '空时、速率常数须为正，转化率在 [0,1)，换热参数 β 非负。')
    require(math.isclose(k*(1-x),x/tau,rel_tol=1e-7,abs_tol=1e-10),
            '候选点不满足物料衡算，需先确认稳态再做线性化。')
    a,b=-k-1/tau,slope*(1-x)
    c,d=-theta*k,theta*b-(1+beta)/tau
    trace=math.fsum((a,d))
    determinant=math.fsum((a*d,-b*c))
    trace_tol=1e-10*(abs(a)+abs(d))
    det_tol=1e-10*(abs(a*d)+abs(b*c))
    if determinant < -det_tol or trace > trace_tol:
        status=-1
        conclusion='至少一个特征值实部为正，局部不稳定。'
    elif trace < -trace_tol and determinant > det_tol:
        status=1
        conclusion='迹为负且行列式为正，两特征值实部为负，局部渐近稳定。'
    else:
        status=0
        conclusion='接近零特征值或零实部，线性化不能判定渐近稳定性。'
    values=dict(j_11=a,j_12=b,j_21=c,j_22=d,trace=trace,determinant=determinant,stability=status)
    return Solution(values,
        '恒密度全混釜，夹套温度固定，热容与反应焓恒定，无额外动态状态。'
        '物料动态 dX/dt=k(T)(1−X)−X/τ，'
        '能量动态 dT/dt=[T₀−T+β(T_c−T)]/τ+θk(T)(1−X)。'
        '在题给稳态对 (X,T) 求偏导。反应放热项用实际反应速率，J₂₁=−θk。'
        '迹用 min⁻¹，行列式用 min⁻²。'+conclusion,
        '[R-STABILITY] 非等温全混釜的双变量物料与能量衡算')


def tabulated_rate(data):
    choices={key:data.get(key,'') for key in ('axis','method','basis')}
    axis,method,basis=(choices[key].lower() for key in ('axis','method','basis'))
    require(axis in ('c','x') and method in ('r','inv','trap'),
            '填写 axis=c（浓度）或 x（转化率），并按题意选 method=r、inv、trap。')
    require({'s','r','start','end'}<=data.keys(),'需要表的 s、r 两列和起止值 start、end。')
    p=fields({key:val for key,val in data.items() if key not in (*choices,'s','r')},
             'start end','q' if axis=='c' else 'fa')
    s,rates=([number(value) for value in data[key].split(',')] for key in ('s','r'))
    require(len(s)==len(rates) and len(s)>=2,'表两列长度须相同且至少两点。')
    if s[0]>s[-1]:
        s.reverse()
        rates.reverse()
    require(all(b>a for a,b in zip(s,s[1:])) and s[0]>=0 and (axis=='c' or s[-1]<=1),
            '表的横坐标必须严格单调，无重复，物理范围正确。')
    start,end=p['start'],p['end']
    lo,hi=(end,start) if axis=='c' else (start,end)
    require(s[0]<=lo<=hi<=s[-1],'上下限要落在原表范围内，且浓度从高到低、转化率从低到高。')
    if axis=='x':
        require(('fa' in p and basis in ('体积','质量')) or ('fa' not in p and not basis),
                '由转化率积分换算体积或装量要同时给 fa 和速率基准 basis=体积/质量。')
    else:
        require(not basis,'浓度积分已按体积速率输入，无需填写 basis。')
    require(all(p[key]>0 for key in ('q','fa') if key in p),'换算用的 q 或 fa 必须为正。')
    points=[lo,*[v for v in s if lo<v<hi],hi]
    # Use the bracket on the original table for each off-grid endpoint.
    def ordinate(x,inverse=False):
        right=bisect_left(s,x)
        if s[right]==x:
            rate=rates[right]
            require(rate>0,'积分路径上存在零或负的 A 消耗速率。')
            return 1/rate if inverse else rate
        a,b=rates[right-1:right+1]
        fraction=(x-s[right-1])/(s[right]-s[right-1])
        if inverse:
            require(min(a,b)>0,'倒数插值所在的括点有零或负速率。')
            return (1-fraction)/a+fraction/b
        rate=a+(b-a)*fraction
        require(rate>0,'积分路径上存在零或负的 A 消耗速率。')
        return rate

    y=[ordinate(v,method=='inv') for v in points]

    def interval(width,a,b):
        if method=='inv':
            return width*(a+b)/2
        if method=='trap':
            return width*(1/a+1/b)/2
        if a==b:
            return width/a
        delta=b-a
        log_change=math.log1p(delta/a) if abs(delta)<0.5*a else math.log(b)-math.log(a)
        return width*log_change/delta

    value=math.fsum(interval(b-a,u,v) for a,b,u,v in zip(points,points[1:],y,y[1:]))
    mn,mx=y[0],y[-1]
    if method=='inv':
        mn,mx=1/mn,1/mx
    first,last=(mx,mn) if axis=='c' else (mn,mx)
    result=dict(rate_start=first,rate_end=last,nodes=len(points) if lo!=hi else 1)
    law={'r':'在速率 r 上线性插值，分段解析积分 1/r。',
         'inv':'在倒数 1/r 上线性插值，对倒数逐段作梯形积分。输入端点速率为该倒数的倒数。',
         'trap':'在速率 r 上插值到缺失端点，再按所有积分节点的 1/r 作梯形积分。'}[method]
    if axis=='c':
        result['tau']=value
        if 'q' in p:
            result['v']=p['q']*value
        law+='适用于等容间歇或等密度稳态 PFR 的浓度积分，C 用 mol/L，速率用 mol/(L·min)，q 用 L/min。'
    else:
        result['integral']=value
        if 'fa' in p:
            result['v' if basis=='体积' else 'w']=p['fa']*value
        law+='按转化率积分，时间基准必须一致。体积基准给 L；每 kg 催化剂速率基准给 kg。'
    return Solution(result,law+'使用候选区间内的原始节点，端点超出时需补表。','[R-TABLE] 作业答案.pdf PDF 第 3–4、10 页')


def compare_rate_interpolation_evidence(question):
    """Run the same measured rate table through each specified interpolation."""
    q=normalized_units(question)
    if not (all(word in q for word in ('液相','间歇','线性'))
            and re.search(r'恒温|等温',q) and re.search(r'恒容|等容',q)
            and re.search(r'(?:耗率|速率)\s*[qr]?\s*线性',q,re.I)
            and re.search(r'(?:倒数\s*)?1\s*/\s*[qr]\s*线性',q,re.I)):
        return None
    if re.search(r'非恒|非等温|不恒|变容|流入|持续加料|温度变化|三次插值|副反应|多组数据',q):
        return None
    value=r'('+NUMBER+r')'
    data=r'('+NUMBER+r'(?:\s*[,、]\s*'+NUMBER+r')+)(?=\s*[,;。!?]|$)'
    equal=r'\s*(?:为|=|:)\s*'
    concentrations=re.findall(r'\bc_?[a-z]\s*/\s*\(\s*([a-z\d^/]+)\s*\)'+equal+data,q,re.I)
    rates=re.findall(r'(?<![a-z0-9_])(?:q|r_?[a-z]?)\s*/\s*\[([^\]\n]+)\]'+equal+data,q,re.I)
    limits=re.findall(r'浓度(?:由|从)\s*'+value+r'\s*(?:降到|降低到|减到|降至)\s*'+value+r'\s*([a-z\d^/]+)',q,re.I)
    if any(len(items)!=1 for items in (concentrations,rates,limits)):
        return None
    try:
        scale_c,scale_r,scale_limits=[unit_basis(unit) for unit in (concentrations[0][0],rates[0][0],limits[0][2])]
        c_dimensions=unit_basis('mol/m^3')[0]
        r_dimensions=unit_basis('mol/(m^3·s)')[0]
        if not all((scale_c,scale_r,scale_limits)) or scale_c[0]!=c_dimensions or scale_limits[0]!=c_dimensions or scale_r[0]!=r_dimensions:
            return None
        start,end=[number(cell)*scale_limits[1]/1000 for cell in limits[0][:2]]
        grid=[number(cell.strip())*scale_c[1]/1000 for cell in re.split(r'[,、]',concentrations[0][1])]
        velocities=[number(cell.strip())*scale_r[1]*60/1000 for cell in re.split(r'[,、]',rates[0][1])]
        columns={key:','.join(format(item,'.17g') for item in values) for key,values in (('s',grid),('r',velocities))}
        settings=dict(axis='c',start=format(start,'.17g'),end=format(end,'.17g'),**columns)
        time_rate,time_inv=[tabulated_rate(dict(settings,method=mode)).values['tau'] for mode in ('r','inv')]
        if min(time_rate,time_inv)<0 or not all(map(math.isfinite,(time_rate,time_inv))):
            return None
        equal_times=math.isclose(time_rate,time_inv,rel_tol=2e-13,abs_tol=1e-13)
        if time_rate>time_inv and not equal_times:
            return None
    except (ArithmeticError,TypeError,ValueError):
        return None
    comparison=('本段两者积分相等或差值低于所用数值精度。' if equal_times else '本表两种插值不等，原速率线性的积分较小。')
    return ('恒容间歇用正耗率 q=−dC_A/dt，所以 t=∫从 C_end 到 C_start dC_A/q(C_A)。'
            '把浓度与耗率的体积基准统一，计算用分钟。'
            '按 q 线性插值，每段积分为 ΔC·ln(q₂/q₁)/(q₂−q₁)，等速率段取 ΔC/q₁。'
            f'原速率线性积分 t_r={time_rate:.10g} min。'
            '按倒数 1/q 线性插值，逐段取 ΔC(1/q₁+1/q₂)/2。'
            f'倒数线性积分 t_inv={time_inv:.10g} min。'
            '正速率的倒数是严格凸函数。对 q 线性插值再取倒数，其值不超过连接两端倒数的线段。'
            '只要积分经过一个长度非零且端速不同的段，原速率法就严格较小。'+comparison)


def chart_reading(data):
    scale,kind,curve=(data.get(key,'') for key in ('scale','kind','curve'))
    require(curve.strip(),'需提供已识别的曲线标签 curve。')
    require(scale in ('linear','log') and kind in ('remaining','direct'),
            '标明 scale=linear/log 和 kind=remaining（剩余分率）/direct（纵轴原值）。')
    p=fields({key:val for key,val in data.items() if key not in ('scale','kind','curve')},'p1 p2 v1 v2 p dp')
    p1,p2,v1,v2=p['p1'],p['p2'],p['v1'],p['v2']
    center,dp=p['p'],p['dp']
    require(p1!=p2 and v1!=v2 and dp>=0 and min(p1,p2)<=center-dp<=center+dp<=max(p1,p2),
            '两刻度须不同，读数和 dp 的整个范围应由这两刻度夹住。')
    require(scale!='log' or min(v1,v2)>0,'对数轴刻度值都须为正。')
    require(kind!='remaining' or (0<=min(v1,v2) and max(v1,v2)<=1),'剩余分率必须在 0 到 1。')

    def convert(y):
        f=(y-p1)/(p2-p1)
        if scale=='log':
            return 10**((1-f)*math.log10(v1)+f*math.log10(v2))
        return (1-f)*v1+f*v2

    low,high=sorted((convert(center-dp),convert(center+dp)))
    value=convert(center)
    values={'value':value,'lower':low,'upper':high}
    if kind=='remaining':
        values.update(x=1-value,x_lower=1-high,x_upper=1-low)
    note=('图上近似，使用已人工识别的曲线 '+curve+'。'
          +('先线性插值 log₁₀(纵轴值)，再还原。' if scale=='log' else '在线性轴上按距离比例插值。')+
          '上下限只反映输入的读点误差 dp。')
    if kind=='remaining':
        note+='纵轴为剩余分率，转化率 X=1−value。'
    return Solution(values,note,'[R-CHART] 反应工程4.2.pdf PDF 第 28 页；反应工程9.2.pdf PDF 第 26 页',
                    precision=4)


def marked_rate_chart_evidence(question):
    """Use confirmed label-to-line membership for a temperature-conversion diagram."""
    q = normalize_numeric_text(question)
    if not ('已核对' in q and re.search(r'曲线1[^。]{0,24}(?:零净速率|平衡曲线)',q)
            and re.search(r'曲线2[^。]{0,24}固定\s*(?:转化率\s*)?x\s*下[^。]{0,24}温度[^。]{0,28}'
                          r'(?:速率最大|最大速率|速率最大值)',q)
            and re.search(r'速率为零|零速率',q) and re.search(r'最大速率点|最大值',q)):
        return None
    if re.search(r'曲线1[^。]{0,12}(?:不是|不代表)|交于多点|交点不确定|负净速率|多个峰|'
                 r'竖轴对数|厚度误差|读出[^。]{0,8}(?:温度值|转化率数值)',q):
        return None
    axes = re.findall(r'(横轴|纵轴)\s*([tx])\s*(?:为\s*)?(温度|转化率)',q)
    if (len(axes)!=2 or {axis for axis,_,_ in axes}!={'横轴','纵轴'} or {v for _,v,_ in axes}!={'t','x'}
            or any(name!=('温度' if variable=='t' else '转化率') for _,variable,name in axes)):
        return None

    label = r'([a-z])'
    groups = re.findall(r'(水平|竖直|垂直)(?:操作)?线[^。]{0,44}(?:依次)?标为\s*'+label+
                        r'\s*[、,]\s*'+label+r'\s*[、,]\s*'+label+r'(?![a-z\d]|\s*[、,]\s*[a-z])',q)
    intersections = re.findall(r'(?<![a-z\d_])'+label+r'\s*[、,]\s*'+label+
                               r'\s*分别与曲线([12])相交',q)
    if len(groups)!=2 or len(intersections)!=2:
        return None
    lines = {'水平' if direction=='水平' else '竖直':''.join(points).upper() for direction,*points in groups}
    if len(lines)!=2 or len(set(''.join(lines.values())))!=6:
        return None
    crossing = {curve:{first.upper(),second.upper()} for first,second,curve in intersections}
    if set(crossing)!={'1','2'} or not crossing['1'].isdisjoint(crossing['2']):
        return None
    axis_variables = {axis:value.upper() for axis,value,_ in axes}
    fixed = {'水平':axis_variables['纵轴'],'竖直':axis_variables['横轴']}
    assignments = []
    for direction,points in lines.items():
        zero = crossing['1'].intersection(points)
        best = crossing['2'].intersection(points)
        if len(zero)!=1 or len(best)!=1:
            return None
        location = zero.pop()
        variable = fixed[direction]
        explanation = (f'{points} 是{direction}线，沿线固定 {variable}，'
                       f'与曲线①相交的 {location} 是零净速率点。')
        if variable=='X':
            peak = best.pop()
            explanation += f'沿线比较 T，曲线②给出该固定 X 的净速率峰，故 {peak} 是最大速率点。'
        else:
            explanation += ('沿线比较 X，曲线②提供的条件是固定 X 下的温度最优。'
                            '判定本线最大速率点还需该温度下的速率与 X 的关系或单调条件。')
        assignments.append(explanation)
    return '按题给已核对的线条与交点作答。' + ''.join(assignments)


def interstage_mixing_evidence(question):
    """Use distinct heat-capacity and cumulative-reactant bases for cold feed mixing."""
    q=normalize_numeric_text(question)
    if not (all(term in q for term in ('冷料','热容流率','转化率','混合'))
            and re.search(r'级间无反应|级间[^。;]{0,10}不发生反应|混合时无反应',q)
            and re.search(r'累计\s*[a-z]\s*进料|累计进料[^。;]{0,12}转化',q)):
        return None
    if re.search(r'同时换热|对外散热|给定换热量|比热随|反应仍进行|有物料抽出|相变',q):
        return None
    value=r'('+NUMBER+r')'
    equal=r'\s*(?:为|是|=|:)?\s*'
    degree=r'\s*(k|°\s*c)'
    hot=re.findall(r'(?:第一|第1)反应段出口(?:的)?温度'+equal+value+degree,q)
    cold=re.findall(r'冷料温度'+equal+value+degree,q)
    x_hot=re.findall(r'(?:原|出口)?转化率'+equal+value+r'\s*(%?)(?=\s*[,;。！!?、]|$)',q)
    added=re.findall(r'冷料\s*([a-z])\s*摩尔流量为第一段入口\s*\1\s*摩尔流量的\s*'+value+r'\s*(%?)'
                     r'(?=\s*[,;。！!?、]|$)',q)
    capacity=re.findall(r'冷料(?:与|和)热(?:出料|物流)的热容流率比'+equal+value+r'\s*[:∶]\s*'+value,q)
    if any(len(items)!=1 for items in (hot,cold,x_hot,added,capacity)):
        return None
    try:
        t1,t2=(number(item[0])+(273.15 if '°' in item[1] else 0) for item in (hot[0],cold[0]))
        conversion=number(x_hot[0][0])/(100 if x_hot[0][1] else 1)
        relative=number(added[0][1])/(100 if added[0][2] else 1)
        c_cold,c_hot=map(number,capacity[0])
        if not (min(t1,t2,c_hot,c_cold,relative)>0 and t1>t2 and 0<=conversion<=1):
            return None
        proportion=c_cold/(c_hot+c_cold)
        temperature=t1+proportion*(t2-t1)
        total=1+relative
        new_conversion=conversion/total
        if not t2<=temperature<=t1 or not math.isclose(new_conversion*total,conversion,rel_tol=2e-12):
            return None
    except (ValueError,ArithmeticError):
        return None
    species=added[0][0].upper()
    axes = re.findall(r'(横轴|纵轴)\s*(?:为)?\s*(温度|转化率|[tx])',q)
    labels = {'t':'温度','x':'转化率'}
    variables = {axis:labels.get(variable,variable) for axis,variable in axes} if len(axes)==2 else {}
    if variables=={'横轴':'温度','纵轴':'转化率'}:
        line='图上 T 为横轴且 X 为纵轴时，间接冷却在图中沿水平方向向左。'
    elif variables=={'横轴':'转化率','纵轴':'温度'}:
        line='图上 X 为横轴且 T 为纵轴时，间接冷却在图中沿竖直方向向下。'
    else:
        line='按轴标确认恒 X 线的方向。'
    return (f'无反应时，间接换热只让 T 降低，且没有新增 {species}，原转化率恒定。'+line+
            f'直接加冷料时，已消耗 {species} 的流率仍为最初入口的 {conversion:.10g} 倍。'
            f'混合后已加入的 {species} 流率变成原入口的 1+{relative:.10g}={total:.10g} 倍，'
            f'按新累计基准 X={conversion:.10g}/{total:.10g}={new_conversion:.10g}。'
            f'按无外部换热且热容流率恒定的混合衡算，冷料分到热容流率的 {proportion:.10g}，'
            f'T_mix=T_hot+{proportion:.10g}(T_cold−T_hot)={temperature:.10g} K。'
            '冷料使 T 下降，已有消耗时累计基准下的 X 也下降。')


def adiabatic_beds_evidence(question):
    """Integrate catalyst weight across equal temperature rises and changing feed composition."""
    q = normalized_units(question).lower()
    if not (all(word in q for word in ('绝热','平推','固定床','间接冷却','恒压','理想气体','无产物','稳态'))
            and re.search(r'不加料\s*不分流|不补料\s*不分流|无级间加料或分流',q)
            and re.search(r'(?:各段|每段)(?:床)?入口温度(?:都)?相同',q)
            and re.search(r'(?<![0-9a-z+])a\s*\+\s*b\s*(?:→|->)\s*r\s*\+\s*s(?![a-z0-9]|\s*\+)',q)
            and re.search(r'\bq_?w\s*=\s*k\s*\(t\)\s*y_?a\s*y_?b\b',q)):
        return None
    if re.search(r'非绝热|非稳|非恒|变压|压降|逆反应|副反应|段间反应|循环气|回流|热损失|换热面积',q):
        return None
    value = r'('+NUMBER+r')\s*'
    assign = r'\s*(?:为|=|:)?\s*'
    stages = re.findall(r'([2-9两二三四五六七八九])\s*段\s*绝热平推固定床',q)
    feeds = re.findall(r'入口\s*a[,、]\s*b[,、]\s*惰性(?:各|分别)?'+assign
                       +value+r'[,、]\s*'+value+r'[,、]\s*'+value+r'(kmol|mol)\s*/\s*(s|min|h)',q)
    cp = re.findall(r'(?:平均定压热容|定压热容)恒(?:取|为)'+assign+value+r'(kj|j)\s*/\s*\((kmol|mol)\s*[·*]\s*k\)',q)
    heat = re.findall(r'每消耗\s*1\s*(mol|kmol)\s*a\s*放热'+assign+value+r'(j|kj)\b',q)
    out = re.findall(r'(?:各段|每段)出口温度(?:均|都)'+assign+value+r'(k|°c)\b',q)
    x = re.findall(r'最终\s*a\s*的累计转化率'+assign+value+r'(%?)',q)
    ref = re.findall(r'\bk\s*\(\s*'+value+r'(k|°c)\s*\)\s*=\s*'+value+r'(kmol|mol)\s*/\s*\(kg\s*[·*]\s*(s|min|h)\)',q)
    energies = re.findall(r'活化能'+assign+value+r'(j|kj)\s*/\s*(kmol|mol)',q)
    if any(len(column)!=1 for column in (stages,feeds,cp,heat,out,x,ref,energies)):
        return None
    weights = []
    try:
        counts = dict(zip('两二三四五六七八九',(2,2,3,4,5,6,7,8,9)))
        n = counts[stages[0]] if stages[0] in counts else int(stages[0])
        amount = {'mol':1,'kmol':1000}
        energy = {'j':1,'kj':1000}
        feed_scale = amount[feeds[0][-2]]/TIME_IN_SECONDS[feeds[0][-1]]
        fa,fb,fi = [number(cell)*feed_scale for cell in feeds[0][:3]]
        heat_capacity = number(cp[0][0])*energy[cp[0][1]]/amount[cp[0][2]]
        exothermic = number(heat[0][1])*energy[heat[0][2]]/amount[heat[0][0]]
        final_temp = number(out[0][0])+(273.15 if out[0][1]=='°c' else 0)
        end_x = number(x[0][0])/(100 if x[0][1]=='%' else 1)
        ref_temp = number(ref[0][0])+(273.15 if ref[0][1]=='°c' else 0)
        ref_rate = number(ref[0][2])*amount[ref[0][3]]/TIME_IN_SECONDS[ref[0][4]]
        ea = number(energies[0][0])*energy[energies[0][1]]/amount[energies[0][2]]
        if min(fa,fb,heat_capacity,exothermic)<=0 or fi<0 or not 0<end_x<min(1,fb/fa):
            return None
        ft = math.fsum((fa,fb,fi))
        beta = (exothermic/heat_capacity)*(fa/ft)
        dx = end_x/n
        inlet = final_temp-beta*dx
        if inlet<=0 or not math.isfinite(inlet):
            return None
        log_k = arrhenius(dict(kref=ref_rate,tref=ref_temp,ea=ea))
        breaks = [i*dx for i in range(n)]+[end_x]

        def mass_per_log_remaining(z, start_x):
            remaining = math.exp(-z)
            conv = -math.expm1(-z)
            left_b = (fb-fa)+fa*remaining
            rate = math.exp(log_k(inlet+beta*(conv-start_x)))
            return ft*(ft/left_b)/rate

        for start_x,stop_x in zip(breaks,breaks[1:]):
            weight,_ = integrate_refined(lambda z:mass_per_log_remaining(z,start_x),
                                         -math.log1p(-start_x),-math.log1p(-stop_x))
            if weight<=0 or not math.isfinite(weight):
                return None
            weights.append(weight)
    except (ValueError, ArithmeticError):
        return None
    x_text = '、'.join(f'{value:.10g}' for value in breaks[1:])
    w_text = '、'.join(f'{value:.10g}' for value in weights)
    return (f'计量摩尔数不变，F_t={ft:.10g} mol/s。'
            'y_A=F_A0(1−X)/F_t，y_B=(F_B0−F_A0X)/F_t。'
            f'绝热床 F_t C_p dT=(−ΔH)F_A0 dX，β=dT/dX={beta:.10g} K。'
            f'各床的入口温度彼此相同，出口温度也彼此相同，所以每床增加 ΔX={dx:.10g}，累计出口 X 为 {x_text}。'
            f'共同入口 T_in={inlet:.10g} K，第 j 段 T(X)=T_in+β(X−X_j,in)。'
            'k(T)=k_ref exp[−Ea/R·(1/T−1/T_ref)]。'
            '质量基准 dW=F_A0 dX/[k(T)y_Ay_B]。'
            f'分段加密积分得各段 W 为 {w_text} kg，总 W={math.fsum(weights):.10g} kg。'
            '沿后续床层在相同温度处，A 和 B 的摩尔分率均比前一床低，因此同样的 ΔX 需要更多催化剂。')


def per_a_energy(data):
    p=fields(data,'dh0 t0 dnu a')
    require(p['t0']>0 and p['a']>0,'初温须用正的绝对温度，A 的计量消耗量须为正。')
    du=(p['dh0']-p['dnu']*GAS_CONSTANT*p['t0'])/p['a']
    return Solution({'du':du},
                    '理想气体。输入 dh0、dnu 按每摩尔反应进度计，a 是该进度消耗的 A 摩尔数。'
                    '按每摩尔 A 的内能 ΔU_A=(ΔH_r−Δν_gRT₀)/a。',
                    '[R-HEAT] 反应工程5.1.pdf PDF 第 7–10 页')


def rate_zero(data):
    p=fields(data,'x1 x2 r1 r2 x')
    require(0<=p['x1']<p['x2']<=1 and p['x1']<=p['x']<=p['x2'],
            '需要同一段内的转化率节点；目标须由二者夹住。')
    require(p['r1']>0>=p['r2'],'只适用于本段净消耗速率由正降至零或负的线性假设。')
    root=p['x1']+(p['x2']-p['x1'])*p['r1']/(p['r1']-p['r2'])
    possible=int(p['x']<root and not math.isclose(p['x'],root,abs_tol=2e-14,rel_tol=0))
    note=('在有符号的 r 上线性插值，零点 X₀=X₁+(X₂−X₁)r₁/(r₁−r₂)。'
          +('目标在本段零点之前，本段积分可有限。' if possible else
            '从较低转化率的正速率侧出发，1/r 的积分在零点对数发散；目标达到或超过零点时不能用有限体积实现。'))
    return Solution({'x_zero':root,'attainable_in_segment':possible},note,
                    '[R-TABLE] 速率表线性假设及平推流物料衡算')


def solve_advanced(mode,data):
    route={'绝热间歇':batch_time,'非等温平推':hot_pfr,'非等温全混':hot_cstr,
           '热态核对':lambda args:hot_cstr(args,check_only=True),
           '速率表':tabulated_rate,'读图':chart_reading,'内能换基准':per_a_energy,'速率零点':rate_zero,
           '稳态稳定性':cstr_stability}.get(mode)
    require(route is not None,'题型未收录。输入 /解 查看已有题型。')
    return route(data)


def bound_values(q,label,units):
    return re.findall(r'(?<![a-z0-9_./])(?:'+label+r')\s*=\s*(?:(?!\s*'+NUMBER
                      +r')[^=,;。；、!?\n]{1,42}=\s*)?('+NUMBER+r')(?![.0-9])'+units,q)


def cstr_stability_question(q):
    if not (all(w in q for w in ('非等温','全混','不可逆','一级'))
            and re.search(r'恒密度|等密度',q) and re.search(r'已知稳态|给定稳态|该点(?:为|是)稳态',q)
            and re.search(r'定反应焓(?:与|和|、)?(?:定)?热容|热容与反应焓恒定|热容和反应焓恒定',q)
            and re.search(r'夹套(?:温度固定|温度恒定|恒温)|冷却介质(?:恒温|温度固定|温度恒定)',q)
            and re.search(r'稳定性|线性化|迹和行列式',q)
            and not re.search(r'非一级|(?<!不)可逆|变密度|回流|加料|串联|时滞|非稳态|动态夹套|'
                              r'两种工况|多反应|选出全部|全局稳定',q)):
        return None
    per_min=r'\s*(?:min\s*\^?\s*-1|/\s*min)\b'
    labels={'tau':(r'τ|tau|空时',r'\s*min\b'),
            'x':(r'x(?:\*|_?s)?',r'(?!\s*%)'),
            'k':(r'k\s*\(\s*t(?:\*|_?s)?\s*\)',per_min),
            'dkdt':(r'dk\s*/\s*dt',per_min+r'\s*[·*]?\s*k\s*\^?\s*-1\b'),
            'theta':(r'θ|theta',r'\s*k\b'),
            'beta':(r'β|beta',r'(?!\s*%)')}
    params={}
    for key,(label,unit) in labels.items():
        values=bound_values(q,label,unit+r'(?=\s*(?:[,;。；、!?]|$))')
        if len(values)!=1:
            return None
        params[key]=values[0]
    return cstr_stability(params)


def arrhenius_trend_question(q):
    if not ('arrhenius' in q or '阿伦尼乌斯' in q):
        return None
    if not (all(w in q for w in ('活化能','指前因子','横轴','纵轴'))
            and re.search(r'趋势线|拟合|回归',q) and re.search(r't\s*用\s*k\b|绝对温度|温度单位(?:为|是)?\s*k\b',q)
            and not re.search(r'摄氏|°\s*c|非线性|同时预测|另求|还求|多元|新温度',q)):
        return None
    factor=re.findall(r'横轴\s*(?:(?:x\s*)?=\s*)?('+NUMBER+r')\s*/\s*t\b(?=\s*[(,;。；])',q)
    logarithms=re.findall(r'纵轴\s*(?:(?:y\s*)?=\s*)?(ln|log\s*10)\s*(?:\(\s*k\s*\)|k)\s*(?=[,;。；])',q)
    lines=re.findall(r'(?<![a-z0-9_])y\s*=\s*('+NUMBER+r')\s*[·*]?\s*x\s*([+-])\s*('+NUMBER+r')'
                     r'(?=\s*(?:[,。;；、!?]|$))',q)
    if len(factor)!=1 or len(logarithms)!=1 or len(lines)!=1:
        return None
    scale=number(factor[0])
    require(scale>0,'横轴 S/T 的尺度因子 S 须为正。')
    slope,sign,intercept=lines[0]
    m=number(slope)
    b=number(sign+intercept)
    natural=logarithms[0]=='ln'
    conversion=1 if natural else math.log(10)
    heat=-m*scale*GAS_CONSTANT*conversion/1000
    prefactor=math.exp(b) if natural else 10.0**b
    axis='ln k' if natural else 'log₁₀ k'
    factor_note='1' if natural else 'ln(10)'
    inverse_note='exp(b)' if natural else '10^b'
    return Solution(dict(ea_kj_mol=heat,k0=prefactor),
        f'横轴 x={scale:g}/T（T 用 K），纵轴为 {axis}。自然对数换算系数 L={factor_note}。'
        '根据 Arrhenius 公式，斜率 m=−E_a/(S·R·L)，所以 E_a=−m·S·R·L。'
        f'从 J/mol 除以 1000 得 kJ/mol。截距 b 给 k₀={inverse_note}，单位与作图前的 k 相同。',
        '[M11] 做题方法.md 的 Arrhenius 一元趋势线')


def pressure_arrhenius_evidence(question):
    """Cross-check a two-temperature pressure-to-concentration rate conversion."""
    q = unicodedata.normalize('NFKC',question).lower().replace('−','-')
    if not ('理想气体' in q and '活化能' in q and re.search(r'浓度(?:基准|速率式|式)',q)):
        return None
    if re.search(r'非理想|逸度|回归|不同机理|不同单位|并行反应|平行反应',q):
        return None
    temps = list(re.finditer(r'(?<![a-z\d.])('+NUMBER+r')\s*(k|°\s*c)(?![a-z\d])',q))
    if len(temps)!=2:
        return None
    pressure_units = set(re.findall(r'(?<![a-z])(?:kpa|mpa|pa)(?![a-z])',q))
    if len(pressure_units)>1:
        return None

    law = (r'(?<![a-z\d_])-\s*r_?([a-z])\s*=\s*('+NUMBER+r')\s*(?:[×·*]\s*)?'
           r'p_?\1(?:\s*\^\s*\(?('+NUMBER+r')\)?|('+NUMBER+r'))?'
           r'(?=\s*(?:mol|mmol|kmol|[,;。]|$))')
    rates = list(re.finditer(law,q))
    if len(rates)==1 and re.search(r'均(?:得|为|满足|有)|两温度下(?:相同|一致)',q):
        rates *= 2
    elif not (len(rates)==2 and temps[0].start()<rates[0].start()<temps[1].start()<rates[1].start()
              and re.search(r'(?:同一|相同)(?:的)?(?:压力|分压)(?:和|与|及)(?:反应)?速率(?:单位|基准)',q)):
        return None
    if rates[0][1]!=rates[1][1]:
        return None

    reference_gas_constant = re.search(r'(?<![a-z\d_])r\s*=\s*('+NUMBER+r')',q)
    if reference_gas_constant and not re.match(r'\s*j\s*/\s*\(mol\s*[·⋅*]\s*k\)',q[reference_gas_constant.end():]):
        return None

    try:
        t1,t2 = (number(match[1])+(273.15 if '°' in match[2] else 0) for match in temps)
        kp1,kp2 = (number(match[2]) for match in rates)
        n1,n2 = (number(match[3] or match[4] or '1') for match in rates)
        r = number(reference_gas_constant[1]) if reference_gas_constant else GAS_CONSTANT
        if not (min(t1,t2,kp1,kp2,r)>0 and t1!=t2 and n1==n2):
            return None
        log_ratio = math.log(kp2)-math.log(kp1)+n1*(math.log(t2)-math.log(t1))
        activation = r*log_ratio/((1/t1-1/t2)*1000)
        if not math.isfinite(activation):
            return None
    except (ValueError,ArithmeticError):
        return None

    pressure = next(iter(pressure_units),None)
    scaling = {'pa':(1,'Pa'),'kpa':(1000,'kPa'),'mpa':(1e6,'MPa')}
    unit_note = ''
    if pressure is not None:
        divisor,unit = scaling[pressure]
        unit_note = f'若 C 用 mol/m³ 且 p 用 {unit}，R_p={r/divisor:.10g} {unit}·m³/(mol·K)。'
    return ('由理想气体式 p=R_pTC，R_p 与 p、C 的单位配套。'+unit_note+
            f'k_c=k_p(R_pT)^{n1:g}。两点的单位相同时，直接取比值可消去 R_p；用两点比值即可求活化能。'
            f'在 T₁={t1:.9g} K、T₂={t2:.9g} K 下，ln(k_c2/k_c1)=ln(k_p2/k_p1)+'
            f'{n1:.9g} ln(T₂/T₁)={log_ratio:.10g}。\n'
            f'由 E_a=R·ln(k_c2/k_c1)/(1/T₁−1/T₂)，活化能 = {activation:.10g} kJ/mol。')


def reversible_batch_evidence(question):
    """Recover two first-order coefficients from a timed conversion and equilibrium."""
    q=normalize_numeric_text(question)
    if not (all(term in q for term in ('间歇','恒容','一级','平衡'))
            and re.search(r'等温|恒温',q)):
        return None
    if re.search(r'非等温|不等温|非恒容|变容|非一级|零级|二级|分数级|并行|副反应|多个|不同温度|'
                 r'半间歇|补料|连续(?:进料|出料)',q):
        return None
    pair=list(re.finditer(r'(?<![a-z0-9+])([a-z])\s*(?:⇌|↔|⇄|<=>)\s*([a-z])(?![a-z0-9]|\s*\+)',q))
    if (len(pair)!=1 or pair[0][1]==pair[0][2] or re.search(r'[\d+]\s*$',q[:pair[0].start()])
            or len(re.findall(r'⇌|↔|⇄|<=>|→|->',q))!=1):
        return None
    a,p=pair[0].groups()
    bound=r'('+NUMBER+r')\s*(%?)(?=\s*(?:[,;。.!?、]|$))'
    measured=re.findall(r'(?<![a-z\d.])('+NUMBER+r')\s*'+TIME+r'\s*(?:时|后)\s*'+a+
                        r'\s*(?:的)?转化(?:率)?\s*(?:为|达|=|:)?\s*'+bound,q)
    equilibrium=re.findall(r'平衡转化(?:率)?\s*(?:为|达|=|:)?\s*'+bound,q)
    concentrations=[re.findall(r'(?<![a-z\d_])c_?'+species+r'_?0\s*=\s*('+NUMBER+r')'
                               r'(?:\s*(mmol|kmol|mol)\s*/\s*m\^?3)?(?=\s*(?:[,;。.!?、]|$))',q)
                    for species in (a,p)]
    if len(measured)!=1 or len(equilibrium)!=1 or any(len(column)!=1 for column in concentrations):
        return None
    try:
        time,unit,value,percent=measured[0]
        x=number(value)/(100 if percent else 1)
        x_eq=number(equilibrium[0][0])/(100 if equilibrium[0][1] else 1)
        interval=number(time)
        ca0,cp0=(number(column[0][0]) for column in concentrations)
        unit_a,unit_p=(column[0][1] for column in concentrations)
        if interval<=0 or ca0<=0 or cp0<0 or not x_eq or not 0<x/x_eq<1:
            return None
        if cp0>0 and not (unit_a and unit_p):
            return None
        bases={'mol':1,'mmol':.001,'kmol':1000,'':1}
        initial=cp0*bases[unit_p]/(ca0*bases[unit_a])
        if not math.isfinite(initial) or not -initial<x_eq<1:
            return None
        k_sum=-math.log1p(-x/x_eq)/interval
        forward=(x_eq+initial)/(1+initial)*k_sum
        backward=(1-x_eq)/(1+initial)*k_sum
        if min(forward,backward)<=0 or not math.isfinite(k_sum):
            return None
    except (ValueError,ArithmeticError):
        return None
    return (f'令 X=(C_{a.upper()}0−C_{a.upper()})/C_{a.upper()}0，β=C_{p.upper()}0/C_{a.upper()}0={initial:.10g}。'
            '恒容下 dX/dt=k_f(1−X)−k_r(β+X)，平衡转化率 X_e=(k_f−βk_r)/(k_f+k_r)。'
            '由初始 X=0，X(t)=X_e[1−exp(−(k_f+k_r)t)]。'
            f'题给观测点 t={interval:.10g} {unit}、X={x:.10g}，平衡 X_e={x_eq:.10g}。'
            f'代入得 k_f+k_r=−ln(1−X/X_e)/t={k_sum:.10g} {unit}⁻¹，'
            f'k_f=(X_e+β)(k_f+k_r)/(1+β)={forward:.10g} {unit}⁻¹，'
            f'k_r={backward:.10g} {unit}⁻¹。'
            f'净消耗速率为 −r_{a.upper()}=k_fC_{a.upper()}−k_rC_{p.upper()}。'
            '把 X_e 代回右端应等于零，X<X_e 时净消耗为正。')


def film_resistance_evidence(question):
    """Combine physical gas and liquid film coefficients on a common basis."""
    q = re.sub(r'\bhr\b','h',normalized_units(question))
    if not (all(term in q for term in ('气膜','液膜','阻力'))
            and re.search(r'亨利|(?:双|两)膜',q)
            and re.search(r'\bp_?(?:i|ai)\s*=\s*[hH](?:_?a)?\s*(?:[·*×]\s*)?c_?(?:i|ai)(?![a-z0-9_])',q,re.I)):
        return None
    if re.search(r'瞬时反应|快速反应|反应增强|增强因子|界面反应|发生.{0,6}化学反应|吸附|非线性',q):
        return None
    coefficient_patterns = (r'k_?(?:a_?)?g',r'k_?(?:a_?)?l',r'h(?:_?a)?')
    unit_requirements = ('mol/(s·m^2·Pa)','m/s','Pa·m^3/mol')
    converted = []
    for label, required in zip(coefficient_patterns, unit_requirements):
        quantities = re.findall(r'(?<![a-z0-9_])'+label+r'\s*=\s*([^,。;、!\n]+)',q,re.I)
        if len(quantities)!=1:
            return None
        measured = quantity_product(quantities[0].strip().rstrip('.'))
        dimension,_ = unit_basis(required)
        if not measured or measured[0]!=dimension or measured[1]<=0:
            return None
        converted.append(measured[1])
    k_g,k_l,henry = converted
    gas,liquid = 1/k_g,henry/k_l
    total = gas+liquid
    if not (math.isfinite(total) and min(gas,liquid)>0):
        return None
    gas_share,liquid_share = gas/total,liquid/total
    note = ''
    if '忽略' in q:
        if gas < liquid:
            note = '按题意若忽略较小的气膜阻力，取 p_i≈p_G，N≈k_L(p_G/H−C_L)。'
        elif liquid < gas:
            note = '按题意若忽略较小的液膜阻力，取 C_i≈C_L，N≈k_G(p_G−H C_L)。'
        if note:
            note += f'该近似对非零通量的相对偏差为 {min(gas,liquid)/max(gas,liquid):.6%}。'
    return ('以单位面积通量 N=k_G(p_G−p_i)=k_L(C_i−C_L) 为准。代入 p_i=HC_i 并相加，'
            '得到 p_G−HC_L=N(1/k_G+H/k_L)。同一压差基准的气膜阻力为 1/k_G，液膜阻力为 H/k_L。'
            f'统一换到 Pa、mol、m 和 s 后，两项分别为 {gas:.10g} 和 {liquid:.10g} Pa·s·m²/mol，'
            f'占总阻力的 {gas_share:.8%} 和 {liquid_share:.8%}。'
            '保留两膜时 N=(p_G−H C_L)/(1/k_G+H/k_L)，其中 p_G 与 C_L 取各自相的主体值。'+note)


def instantaneous_absorption_evidence(question):
    """Close gas and liquid fluxes for an instantaneous reaction plane."""
    q = normalized_units(question)
    if not (all(term in q for term in ('瞬时反应','气膜','液膜','亨利','反应面','纯物理吸收'))
            and re.search(r'两组分[^。;]{0,12}扩散系数(?:相等|相同)',q)
            and re.search(r'p_?ai\s*=\s*h\s*[·*]?\s*c_?ai\b',q,re.I)
            and re.search(r'主体液相\s*A\s*(?:的)?浓度\s*(?:取|等于|为|=)\s*(?:0(?:\.0*)?(?![\d.])|零)',q,re.I)):
        return None
    if re.search(r'忽略气膜|气膜(?:阻力)?可忽略|扩散系数不等|扩散系数不相等|非瞬时|'
                 r'变膜厚|变温|非等温|多种液相反应物',q):
        return None
    scheme = re.findall(r'(?<![a-z\d_+.])(\d*)\s*a\s*\+\s*(\d*)\s*b\s*(?:→|->)\s*'
                        r'(?:\d*)\s*([a-z])(?![a-z\d_+]|\s*\+)',q,re.I)
    if len(scheme)!=1 or scheme[0][2].lower() in ('a','b'):
        return None

    equal = r'\s*(?:=|为|是|:)?\s*'
    data = []
    for label,unit in (
        (r'气膜系数(?:\s*k_?g)?|k_?g','mol/(m^2·s·Pa)'),
        (r'液膜系数(?:\s*k_?l)?|k_?l','m/s'),
        (r'亨利常数(?:\s*h)?|h','Pa·m^3/mol'),
    ):
        values = re.findall(r'(?<![a-z0-9_])(?:'+label+')'+equal+r'('+NUMBER+r'[^,;。！？!?、\n]*)',q,re.I)
        if len(values)!=1:
            return None
        item = quantity_product(values[0])
        if item is None or item[0]!=unit_basis(unit)[0] or item[1]<=0:
            return None
        data.append(item[1])

    pressure = r'('+NUMBER+r'\s*(?:MPa|kPa|Pa))'
    concentration = r'('+NUMBER+r'\s*(?:mol|kmol|mmol)\s*/\s*(?:L|m\^?3|cm\^?3))'
    pair = pressure+r'\s*[,、]\s*'+concentration
    cases = re.findall(r'(?:两工况|两个工况)[^。;！？!?]{0,64}?分别为\s*'+pair+r'\s*(?:与|和|及|;)\s*'+pair,q)
    if len(cases)!=1:
        return None

    try:
        a,b = (number(raw or '1') for raw in scheme[0][:2])
        if min(a,b)<=0:
            return None
        beta = b/a
        kg,kl,henry = data
        resistance = 1/kg+henry/kl
        if not math.isfinite(resistance):
            return None
        rows = []
        for p_text,b_text in zip(cases[0][::2],cases[0][1::2]):
            p_data,b_data = quantity_product(p_text),quantity_product(b_text)
            if p_data is None or b_data is None or min(p_data[1],b_data[1])<=0:
                return None
            p,bulk_b = p_data[1],b_data[1]
            gas_limit = kg*p
            liquid_supply = kl*bulk_b/beta
            physical = p/resistance
            if gas_limit<=liquid_supply:
                flux,interface = gas_limit,0.0
                position = '界面反应'
            else:
                interface=(gas_limit-liquid_supply)/(kg+kl/henry)
                flux = (p+henry*bulk_b/beta)/resistance
                if not 0<interface<p or not math.isclose(flux,kl*(interface/henry+bulk_b/beta),rel_tol=2e-12):
                    return None
                plane = kl*(interface/henry)/flux
                position = f'反应面在液膜内，距界面的膜厚分率约 {plane:.8g}'
            if not all(map(math.isfinite,(gas_limit,liquid_supply,flux,physical,interface))):
                return None
            rows.append(f'{position}，p_i={interface/1000:.10g} kPa，N_A={3600*flux:.10g} mol/(m²·h)，'
                        f'纯物理通量 {3600*physical:.10g} mol/(m²·h)，强化倍数 {flux/physical:.10g}')
    except (ValueError,ArithmeticError):
        return None

    return (f'每消耗 1 mol A 消耗 β={beta:.10g} mol B。液膜内两组分扩散系数相等，'
            '分段浓度线性，反应面上两者浓度均为零。内部反应面满足 '
            'N_A=k_L(p_i/H+C_B/β)=k_G(p_A−p_i)。令 p_i=0，'
            '若 k_L C_B/β≥k_G p_A，则 B 能扩散到界面，取界面反应和 N_A=k_Gp_A。'
            '其余情形解联立求 p_i 和 N_A。物理基线按连串阻力 N_phys=p_A/(1/k_G+H/k_L)。'
            + '。'.join(f'工况 {i}：{row}' for i,row in enumerate(rows,1))+'。')


def slow_absorption_evidence(question):
    """Balance gas absorption and a slow pseudo-first-order liquid reaction."""
    q = normalized_units(question)
    if not (re.search(r'气液|气—液',q) and '液膜' in q
            and re.search(r'忽略气膜|气膜(?:阻力)?可忽略',q)
            and re.search(r'按(?:总体积|总反应器体积|反应器总体积)计(?:的)?(?:比|气液)?界面积',q)
            and re.search(r'c_?b\s*=?[^。;\n]{0,36}(?:近似常量|近似恒定|保持不变)',q,re.I)
            and re.search(r'[-−]\s*r_?a\s*=\s*k_?2\s*c_?a\s*c_?b\b',q,re.I)
            and re.search(r'p_?a\s*=\s*h_?a\s*c_?ai\b',q,re.I)
            and re.search(r'充分搅拌|充分混合|液相全混',q)):
        return None
    if re.search(r'不可忽略气膜|气体漏失|多个溶质|(?<!不)可逆反应|副反应|非等温|'
                 r'有液相进料|液体外流|液相体积流量|液体出口带走',q):
        return None
    prefix = r'\s*(?:=|为|是|:)?\s*'
    amount = r'('+NUMBER+r')'
    delimiter = r'(?=\s*(?:[,;。!?、]|$))'
    basis = (
        (r'k_?2', 'm^3/(mol·s)'),
        (r'c_?b', 'mol/m^3'),
        (r'总压', 'Pa'),
        (r'h_?a', 'Pa·m^3/mol'),
        (r'd_?a', 'm^2/s'),
        (r'液膜系数|k_?l', 'm/s'),
        (r'(?:界面积\s*)?a', 'm^2/m^3'),
    )
    data = []
    for label,units in basis:
        values = re.findall(r'(?<![a-z0-9_])(?:'+label+r')'+prefix+r'('+NUMBER+r'[^,;。!?、\n]*)',q,re.I)
        if len(values)!=1:
            return None
        parsed = quantity_product(values[0])
        if not parsed or parsed[0]!=unit_basis(units)[0] or parsed[1]<=0:
            return None
        data.append(parsed[1])
    y = re.findall(r'气相(?:中)?\s*a\s*占'+prefix+amount+r'\s*(%?)'+delimiter,q,re.I)
    hold = re.findall(r'(?:液含率|ε_?l)'+prefix+amount+r'\s*(%?)'+delimiter,q,re.I)
    limits = re.findall(r'\bha\s*(?:<=|<|≤)\s*'+amount,q,re.I)
    if len(y)!=1 or len(hold)!=1 or len(limits)!=1:
        return None
    try:
        fraction = number(y[0][0])/(100 if y[0][1] else 1)
        liquid = number(hold[0][0])/(100 if hold[0][1] else 1)
        limit = number(limits[0])
        if not (0<fraction<=1 and 0<liquid<=1 and limit>0):
            return None
        k2,b,pressure,henry,diffusivity,film,area = data
        pseudo = k2*b
        ha = math.sqrt(pseudo*diffusivity)/film
        interface = pressure*fraction/henry
        transfer = film*area
        reacting = pseudo*liquid
        bulk = interface*transfer/(transfer+reacting)
        macro = reacting*bulk
        if not all(map(math.isfinite,(pseudo,ha,interface,transfer,reacting,bulk,macro))):
            return None
    except (ValueError,ArithmeticError):
        return None
    text = (f'先在液相体积基准上求 k₁=k₂C_B={pseudo:.10g} s⁻¹，Ha=√(k₁D_A)/k_L={ha:.10g}。'
            f'忽略气膜时，由题给亨利式求 C_Ai=y_A P/H_A={interface:.10g} mol/m³。')
    if ha>=limit:
        return text+f'Ha 未低于题给 {limit:.10g}，主体反应模型还需给出膜内反应或增强因子的计算条件。'
    return (text+f'Ha 低于题给 {limit:.10g}，近似省略膜内反应。'
            '液体无 A 的进出流率且主体浓度处于准稳态时，按总反应器体积列 k_La(C_Ai−C_AL)=ε_Lk₁C_AL。'
            f'k_La={transfer:.10g} s⁻¹，ε_Lk₁={reacting:.10g} s⁻¹。'
            f'得到 C_AL={bulk:.10g} mol/m³，R_A={macro:.10g} mol/(m³反应器·s)'
            f'，即 {macro/1e6:.10g} mol/(cm³反应器·s)。反应项乘液含率，面积 a 已按总体积。')


def fixed_pellet_film_evidence(question):
    """Balance a specified surface-based first-order efficiency with external film transport."""
    q = normalized_units(question).replace('_cat','')
    if not (all(term in q for term in ('气固','外膜','准稳态','本征','质量基准','有效因子','颗粒外表面积'))
            and re.search(r'等温|恒温',q) and re.search(r'一级|一阶',q)
            and re.search(r'按颗粒表面浓度定义|以表面浓度为基准',q)
            and re.search(r'k_?g[^。;]{0,8}(?:加倍|翻倍)',q,re.I)):
        return None
    if re.search(r'非等温|非一级|副反应|随浓度变化|η 随|粒径分布|外表面积变化|外膜非稳态',q):
        return None
    assignment = r'\s*(?:=|为|是|:)?\s*'
    bases = (
        (r'c_?b',r'(?:mol|kmol|mmol)/(?:m\^?3|L)','mol/m^3'),
        (r'k_?m',r'(?:m\^?3|cm\^?3|L)/\((?:kg|g)[·*](?:s|min|h)\)','m^3/(kg·s)'),
        (r'k_?g',r'(?:m|cm|mm)/(?:s|min|h)','m/s'),
        (r'颗粒外表面积',r'(?:m|cm|mm)\^?2/(?:kg|g)','m^2/kg'),
    )
    values = []
    for label,allowed,unit in bases:
        terms = re.findall(r'(?<![a-z\d_])(?:'+label+')'+assignment+'('+NUMBER+r'\s*'+allowed+r')',q,re.I)
        if len(terms)!=1:
            return None
        measured = quantity_product(terms[0])
        if measured is None or measured[0]!=unit_basis(unit)[0] or measured[1]<=0:
            return None
        values.append(measured[1])
    factors = re.findall(r'有效因子(?:固定|恒定)'+assignment+r'('+NUMBER+r')\s*(%?)',q)
    if len(factors)!=1:
        return None
    try:
        eta = number(factors[0][0])/(100 if factors[0][1] else 1)
        c,km,kg,area = values
        if not 0<eta<=1:
            return None
        g,h = area*kg,eta*km
        ratio = h/g
        surface = c/(1+ratio)
        limit = h*c
        gain = 1+ratio/(2+ratio)
        if not all(map(math.isfinite,(surface,limit,g,h,gain))) or not 0<surface<=c:
            return None
    except (ValueError,ArithmeticError):
        return None
    return ('以每 kg 催化剂为基准。外膜供给 a_m k_g(C_b−C_s)，颗粒实际耗率 η k_m C_s。'
            f'令 G=a_m k_g={g:.10g}、H=ηk_m={h:.10g}，两者单位 m³/(kg·s)。'
            f'准稳态 G(C_b−C_s)=HC_s，所以 C_s=GC_b/(G+H)={surface:.10g} mol/m³。'
            f'宏观正耗率 r=HC_s={h*surface:.10g} mol/(kg·s)。'
            f'只把 k_g 加倍，r_2/r=2(G+H)/(2G+H)={gain:.10g}。'
            f'k_g 趋于无穷大时 C_s→C_b，正耗率趋于 ηk_mC_b={limit:.10g} mol/(kg·s)。')


def semibatch_absorption_evidence(question):
    """Close liquid and dispersed-volume balances for a slow semibatch absorption."""
    q = normalized_units(question)
    if not (all(word in q for word in ('半间歇','鼓泡塔','气液分散体积','气含率','准稳态','纯液','连续等效'))
            and re.search(r'液体(?:实际)?体积不变|液相体积恒定',q)
            and re.search(r'a\s*\+\s*b\s*(?:→|->)\s*r\b',q,re.I)
            and re.search(r'液相本征耗率\s*k\s*c_?a\s*c_?b\b',q,re.I)
            and re.search(r'c_?ai[^。;!]{0,40}固定|界面浓度恒定',q,re.I)
            and re.search(r'气体\s*a\s*(?:持续|连续)供给',q,re.I)):
        return None
    if re.search(r'变体积|非等温|副反应速率|可逆|液体进出|气含率变化|气相浓度变化|整数批数',q):
        return None
    assign = r'\s*(?:为|=|是|:)?\s*'
    value = r'('+NUMBER+r')\s*'
    volume = r'(?:m\^?3|cm\^?3|L)'
    amount = r'(?:kmol|mol)'
    stime = r'(?:s|min|h)'
    length = r'(?:m|cm|mm)'
    specifications = (
        (r'k',volume+r'/\('+amount+r'[·*]'+stime+r'\)','m^3/(mol·s)'),
        (r'c_?ai',amount+'/'+volume,'mol/m^3'),
        (r'd_?a',length+r'\^?2/'+stime,'m^2/s'),
        (r'k_?l',length+'/'+stime,'m/s'),
        (r'a',length+r'\^?2/'+volume,'m^2/m^3'),
        (r'b\s*密度',r'(?:kg|g)/'+volume,'kg/m^3'),
        (r'm_?b',r'(?:kg|g)/'+amount,'kg/mol'),
        (r'm_?r',r'(?:kg|g)/'+amount,'kg/mol'),
        (r'辅助时间',stime,'s'),
        (r'年开工(?:时长)?',stime,'s'),
    )
    measured = []
    for label,allowed,expected in specifications:
        matches = re.findall(r'(?<![a-z0-9_])(?:'+label+r')'+assign+'('+NUMBER+r'\s*'+allowed+r')',q,re.I)
        if len(matches)!=1:
            return None
        parsed = quantity_product(matches[0])
        if (parsed is None or parsed[0]!=unit_basis(expected)[0]
                or (parsed[1]<0 if label=='辅助时间' else parsed[1]<=0)):
            return None
        measured.append(parsed[1])
    limit = re.findall(r'\bha\s*<\s*'+value,q,re.I)
    gas = re.findall(r'气含率'+assign+value+r'(%?)',q)
    target = re.findall(r'\bb\s*终转化率'+assign+value+r'(%?)',q,re.I)
    fill = re.findall(r'分散体占设备容积'+assign+value+r'(%?)',q)
    yield_r = re.findall(r'每耗\s*1\s*(mol|kmol)\s*b\s*产'+assign+value+r'(mol|kmol)\s*r\b',q,re.I)
    capacity = re.findall(r'目标'+assign+value+r'(吨|t|kg)\s*r\b',q,re.I)
    if any(len(items)!=1 for items in (limit,gas,target,fill,yield_r,capacity)):
        return None
    try:
        threshold = number(limit[0])
        fraction,x,fill_fraction = [number(items[0][0])/(100 if items[0][1] else 1) for items in (gas,target,fill)]
        by_unit, by_value, product_unit = yield_r[0]
        yield_product = number(by_value)*unit_basis(product_unit)[1]/unit_basis(by_unit)[1]
        demand = number(capacity[0][0])*(1 if capacity[0][1].lower()=='kg' else 1000)
        if min(threshold,yield_product,demand)<=0 or not (0<=fraction<1 and 0<x<1 and 0<fill_fraction<=1):
            return None
        k,ci,da,kl,area,density,mb,mr,t_aux,hours = measured
        cb0 = density/mb
        ha = math.sqrt(k*cb0*da)/kl
        header = (f'C_B0=ρ_B/M_B={cb0/1000:.10g} kmol/m³。B 逐渐耗尽，所以 '
                  f'Ha_max=√(kC_B0D_A)/k_L={ha:.10g}。')
        if ha>=threshold:
            return header+f'题给阈值为 {threshold:.10g}，需要膜内增强关系才能继续求容量。'
        liquid = 1-fraction
        transfer = kl*area
        alpha = liquid*k*cb0/transfer
        time = (-math.log1p(-x)+alpha*x)/(k*ci)
        batches = hours/(time+t_aux)
        vessel = demand/(batches*mr*yield_product*x*cb0*liquid*fill_fraction)
        if not all(map(math.isfinite,(ha,alpha,time,batches,vessel))) or min(time,batches,vessel)<=0:
            return None
    except (ValueError,ArithmeticError):
        return None
    return (header+f'低于题给阈值 {threshold:.10g}，可用无增强近似。'
            '按分散体体积列 k_La(C_Ai−C_AL)=(1−ε_G)k C_AL C_B，'
            '按液体体积列 −dC_B/dt=k C_AL C_B。'
            f'用 C_B=C_B0(1−X)，令 α=(1−ε_G)kC_B0/(k_La)={alpha:.10g}。'
            f'反应时间 t=[−ln(1−X)+αX]/(kC_Ai)={time:.10g} s={time/60:.10g} min。'
            f'每批加上辅助时间，年等效批数 N={batches:.10g}。'
            f'每批产物质量为 M_R·产率·X·C_B0·V_L，V_L=(1−ε_G)·填充分率·V，设备容积 V={vessel:.10g} m³。')


def local_candidate_question(q):
    if not (all(w in q for w in ('物料衡算','稳态','不可逆','一级'))
            and re.search(r'等密度|恒密度',q) and re.search(r'全混釜|cstr',q)
            and re.search(r'候选|给出该状态',q) and not re.search(
                r'非稳态|非一级|(?<!不)可逆|回流|多釜|平推|串联|或\s*\d|活化能|kref|入口温度下|热容|UA',q,re.I)):
        return None
    k=re.findall(r'(?:此|该|候选)温度(?:附近|下)?(?:的)?\s*(?:速率常数\s*)?(?:k\s*)?(?:=|为|是)?\s*('
                 +NUMBER+r')\s*(?:/\s*min|min\s*\^?-1)(?![a-z\d])',q)
    tau=re.findall(r'(?:空时|τ)\s*(?:为|=)?\s*('+NUMBER+r')\s*min(?![a-z])',q)
    x=re.findall(r'(?:转化率|候选\s*x)\s*(?:为|=)?\s*('+NUMBER+r')\s*(%?)(?=\s*[,。;、!?]|$)',q)
    if len(k)!=1 or len(tau)!=1 or len(x)!=1:
        return None
    rate, residence, predicted=number(k[0]),number(tau[0]),number(x[0][0])/(100 if x[0][1] else 1)
    require(rate>0 and residence>0 and 0<=predicted<=1, '请检查局部速率常数、空时和转化率。')
    da=rate*residence
    residual=predicted-da*(1-predicted)
    meets=math.isclose(predicted,da*(1-predicted),rel_tol=1e-7,abs_tol=1e-10)
    return Solution(dict(x_required=da/(1+da),mass_residual=residual),
        '按候选温度的 k 作出口物料衡算，F_A0 X=V k C_A0(1−X)，故 X=kτ/(1+kτ)。'
        f'代入题给候选 X={predicted:g}，两边差为 X−kτ(1−X)={residual:.8g}。'
        +('候选满足物料衡算，仍须满足该点的热量衡算才能确认稳态。' if meets else
          '候选不满足物料衡算，因此可排除此稳态。')
        +'单点 k 只能核对这一温度。求全部热稳态需要 k(T) 和稳态热量衡算。',
        '[R-COUPLED] 反应工程5.1.pdf 第 9、11 页')


def candidate_question(q):
    if not (all(word in q for word in ('稳态','不可逆','一级','候选'))
            and re.search(r'全混釜|单釜|cstr',q)
            and re.search(r'恒密度|等密度',q)
            and re.search(r'能否|判断|同时满足',q)
            and re.search(r'(?:候选|该)温度(?:下|的|下的)?\s*,?\s*(?:速率常数\s*)?k\s*=',q)
            and not re.search(r'非稳态|非一级|(?<!不)可逆|温度随时间|外部回流|稳定性|热容随',q)):
        return None
    labels={
        't0': (r't_?(?:in|0)',r'\s*k\b'),
        'tc': (r't_?c',r'\s*k\b'),
        'theta':(r'θ|theta',r'\s*k\b'),
        'beta': (r'β|beta',r'(?!\s*%)'),
        'tau':(r'τ|tau|空时',r'\s*min\b'),
        'x':  (r'x(?:_?a)?',r'(?!\s*%)'),
        'k': (r'k',r'\s*(?:min\s*\^?-1\b|/\s*min\b)'),
    }
    params={}
    for name,(label,units) in labels.items():
        assignments=bound_values(q,label,units)
        if name=='tc' and not assignments and not re.search(r'(?<![a-z0-9_])t_?c\s*=',q):
            continue
        if len(assignments)!=1:
            return None
        params[name]=assignments[0]
    temp_prefix=(r'(?<![a-z0-9_])t(?:_?out)?\s*=\s*'
                 r'|(?:候选(?:出口)?温度|出口温度)\s*(?:为|=|是|取|(?=[+-]?[.\d]))\s*')
    specified=re.findall(r'(?:'+temp_prefix+r')('+NUMBER+r')\s*(k|°\s*c)\b(?=\s*(?:[,;。；、!?]|$))',q)
    if re.search(temp_prefix,q):
        if len(specified)!=1 or len(re.findall(temp_prefix,q))!=1:
            return None
        value,unit=specified[0]
        params['temperature']=str(number(value)+(0 if unit=='k' else 273.15))
    return hot_cstr(params,check_only=True)


def gas_coefficients(q):
    """Read a complete single gas reaction in single-letter course notation."""
    if len(re.findall(r'→|->',q)) != 1:
        return None
    coefficient=r'(?:\d+(?:\.\d+)?|\.\d+)'
    term=r'(?:'+coefficient+r'\s*)?[a-z]'
    side=term+r'(?:\s*\+\s*'+term+r')*'
    # Full expression boundaries prevent treating the last term of a longer expression as the whole feed.
    rx=re.search(r'(?<![a-z0-9+./?\-])('+side+r')\s*(?:→|->)\s*('+side+r')'
                 r'(?=\s*(?:[。;,、!?]|反应|进行|在|为|时|$))',q)
    if not rx or re.search(r'[+/?(]\s*$',q[:rx.start()]):
        return None
    def coefficients(side_text):
        result={}
        for part in side_text.split('+'):
            match=re.fullmatch(r'('+coefficient+r')?\s*([a-z])',part.strip())
            amount=number(match[1] or '1')
            if amount<=0:
                raise ValueError('反应式的计量系数必须为正。')
            result[match[2]]=result.get(match[2],0)+amount
        return result
    return coefficients(rx[1]),coefficients(rx[2])


def energy_question(q):
    if not (all(w in q for w in ('理想气体','绝热','内能','反应进度')) and re.search(r'等容|刚性|恒容',q)
            and re.search(r'每(?:摩尔|\s*mol)\s*反应进度',q)
            and re.search(r'每(?:消耗)?\s*(?:摩尔|(?:1\s*)?mol)\s*a',q)
            and re.search(r'关系式|怎样换|怎.*换算|推导|求[^。;]{0,30}内能',q)
            and not re.search(r'数值|代入|定量|(?:焓变|反应焓|\bh|δh|t_?0)\s*(?:为|=)\s*[+\-.\d]|\d\s*(?:kj/mol|j/mol|k\b)',q)):
        return None
    if re.search(r'[液固][相体态]|凝聚|(?<!不)可逆|非理想气体|其他反应|[a-z]\([lsg]\)',q):
        return None
    parsed=gas_coefficients(q)
    if not parsed:
        return None
    feed,products=parsed
    if re.search(r'纯\s*a|初始仅有\s*a',q) and len(feed)>1:
        return None
    a=feed.get('a',0)-products.get('a',0)
    if a<=0:
        return None
    gas_change=math.fsum(products.values())-math.fsum(feed.values())
    return (f'每摩尔反应进度消耗 {a:g} mol A，气体计量增量 Δν_g = {gas_change:g}。\n'
            f'按 A 转化计的 ΔU_A = [ΔH_r − ({gas_change:g})RT₀] / {a:g}。\n'
            '先把进度基准的反应焓换为反应内能，再按消耗的 A 换基准。依据 [R-HEAT]。')


def zero_question(q):
    if not (all(w in q for w in ('平推','线性插值','零点'))
            and re.search(r'(?:由|从)(?:较)?低转化率|正速率侧',q)
            and re.search(r'有限体积|能够达到|能否.*达到',q)):
        return None
    points=re.findall(r'\bx\s*=\s*('+NUMBER+r')\s*时\s*r\s*=\s*('+NUMBER+r')',q)
    target=re.findall(r'(?:求到|达到|反应到|至)\s*x\s*=\s*('+NUMBER+r')',q)
    if len(points)!=2 or len(target)!=1:
        return None
    (x1,r1),(x2,r2)=points
    return rate_zero(dict(x1=x1,x2=x2,r1=r1,r2=r2,x=target[0]))


def two_point_rate_question(q):
    if not (re.search(r'等温',q) and re.search(r'恒密度|等密度',q) and re.search(r'平推|活塞流',q)
            and '正消耗速率' in q and '空时' in q and re.search(r'原速率上.{0,4}线性插值',q)
            and not re.search(r'非等温|变密度|绝热|倒数|额外|管长|体积',q)):
        return None
    pair=r'\s*('+NUMBER+r')\s*[、,]\s*('+NUMBER+r')'
    table=re.search(r'浓度'+pair+r'\s*mol/l\s*分别对应'+pair+r'\s*mol/\(l\s*[·*⋅]\s*min\)',q)
    bounds=re.search(r'(?:由|从)\s*('+NUMBER+r')\s*(?:mol/l\s*)?降(?:至|到)\s*('+NUMBER+r')\s*mol/l',q)
    if not table or not bounds:
        return None
    c1,c2,r1,r2=map(number,table.groups())
    result=tabulated_rate(dict(axis='c',s=','.join(table.groups()[:2]),r=','.join(table.groups()[2:]),
                               start=bounds[1],end=bounds[2],method='r'))
    slope=(r2-r1)/(c2-c1)
    result.explanation+=f' 本区间 r(C)={slope:.9g}·C{r1-slope*c1:+.9g}。由 dτ=−dC/r，'
    if slope==0:
        result.explanation+='τ=(C_in−C_out)/r。'
    else:
        result.explanation+=f'τ=ln(r_in/r_out)/斜率=ln({result.values["rate_start"]:.9g}/{result.values["rate_end"]:.9g})/({slope:.9g})。'
    return result


def table_question(q):
    if not (all(word in q for word in ('等温','液相','平推','解析积分'))
            and re.search(r'等密度|恒密度|等容',q)
            and re.search(r'(?:原速率|在速率|在\s*r\s*上).{0,12}线性插值',q)
            and '空时' in q and not re.search(r'非等温|绝热|变密度|倒数上插值',q)):
        return None
    column=re.search(r'c_?a\s*=\s*\(([^)]+)\)\s*mol\s*/\s*l\b',q)
    rates=re.search(r'(?:正消耗速率|消耗速率表|速率表|消耗速率)\s*=\s*\(([^)]+)\)\s*mol\s*/\s*\(l\s*[·*⋅]\s*min\)',q)
    extent=re.search(r'从\s*('+NUMBER+r')\s*mol/l\s*(?:降|反应)?到\s*('+NUMBER+r')\s*mol/l',q)
    if not all((column,rates,extent)):
        return None
    return tabulated_rate({'axis':'c','s':column[1].replace(' ','').replace('、',','),'r':rates[1].replace(' ','').replace('、',','),
                           'start':extent[1],'end':extent[2],'method':'r'})


def packed_bed_table_question(question):
    """Integrate a mass-based rate table for stated net production in a steady plug-flow bed."""
    q = normalized_units(question)
    q = re.sub(r'_\{([A-Za-z]+)\}', r'_\1', q)
    q = re.sub(r'\\(?:longrightarrow|rightarrow|to)(?![A-Za-z])', '→', q)
    q = q.replace('$','').replace(r'\(', '').replace(r'\)', '')
    if (not re.search(r'固定床|催化床',q)
            or not re.search(r'等温|恒温',q)
            or not re.search(r'(?:催化剂|床层|装填).{0,5}(?:体积|质量|装量)|(?:所需|求).{0,12}催化剂',q)
            or re.search(r'非等温|绝热|非稳态|循环|回流|并联|串联|考虑压降|副反应|选择性|同时求'
                         r'|分别改变|改变进料|改用.{0,5}进料|固定.{0,8}(?:进料|入口)|(?:入口|进料).{0,8}(?:流量不变|流量恒定)'
                         r'|样条|外推|回归|各用.{0,8}插值|比较.{0,8}两种插值',q)):
        return None

    vinyl_chloride = bool(re.search(r'(?<![a-z_0-9])C_?2\s*H_?2\s*\+\s*HCl\s*(?:→|->)'
                                  r'\s*C_?2\s*H_?3\s*Cl(?![a-z_0-9])',q,re.I))
    one_to_one = re.search(r'(?<![a-z_0-9])A(?:\s*\+\s*B)?\s*(?:→|->)\s*R(?![a-z_0-9+])',q,re.I)
    if not (vinyl_chloride or one_to_one):
        return None
    if not (re.search(r'平推|活塞流|\bPFR\b',q,re.I) or (vinyl_chloride and '平流式' in q)):
        return None

    value = r'('+NUMBER+r')'
    assignment = r'\s*(?:为|是|=|:)?\s*'
    capacity = re.findall(r'(?:生产能力|净产量|产品产量|产量|产物(?:的)?质量流量)'+assignment
                          +value+r'\s*((?:kg|g)\s*/\s*(?:h|min|s))(?![A-Za-z0-9^])',q)
    density = re.findall(r'(?:催化剂(?:的)?|床层(?:的)?)?堆积密度'+assignment
                         +value+r'\s*((?:kg|g)\s*/\s*(?:[cm]?m\s*\^?\s*3|L))(?![A-Za-z0-9^])',q)
    molar_mass = re.findall(r'(?:产物(?:的)?摩尔质量|摩尔质量|\bM_?R)'+assignment
                             +value+r'\s*((?:kg|g)\s*/\s*(?:kmol|mol))(?![A-Za-z0-9^])',q)
    if len(capacity)!=1 or len(density)!=1 or len(molar_mass)>1 or (not molar_mass and not vinyl_chloride):
        return None

    targets = re.findall(r'转化率\s*(?:为|是|达到|=|:)\s*'+value+r'\s*(%?)(?=\s*(?:[,;。!?]|$))'
                         r'|(?:达到|取|按)\s*'+value+r'\s*(%?)\s*(?:的\s*)?转化率',q)
    if not targets:
        return None

    frames = {}
    for line in q.splitlines():
        cells = [cell.strip() for cell in line.strip().strip('|').split('|')]
        if len(cells)<3:
            continue
        head = re.sub(r'\s+', '', cells[0])
        if re.fullmatch(r'(?:x_?a|x|a?转化率)(?:[(\[]%[)\]])?',head,re.I):
            if 'x' in frames:
                return None
            frames['x'] = (head,cells[1:])
        elif re.match(r'\(?-r_?a',head,re.I):
            if 'r' in frames:
                return None
            frames['r'] = (head,cells[1:])
    if frames.keys()!={'x','r'}:
        return None
    x_head,x_cells = frames['x']
    rate_head,rate_cells = frames['r']
    rate_head = rate_head.replace('催化剂','').replace('_cat','').replace('⋅','·')
    time_unit,mass_unit,product = r'(?:s|min|h)',r'(?:kg|g)',r'[·*]'
    unit_pair = '(?:'+time_unit+product+mass_unit+'|'+mass_unit+product+time_unit+')'
    rate_basis = re.fullmatch(r'\(?-r_?a(?:,w)?\)?(?:[×·*]10\^([+-]?\d+))?'
                              r'(?:/\[?|\[)(?:10\^([+-]?\d+)[·*×]?)?'
                              r'((?:kmol|mol|mmol)/\('+unit_pair+r'\))\]?',rate_head,re.I)
    if not rate_basis or (rate_basis[1] is not None and rate_basis[2] is not None):
        return None
    power = int(rate_basis[2] or '0')-int(rate_basis[1] or '0')
    if not -18<=power<=18:
        return None

    if re.search(r'先.{0,16}(?:速率|r).{0,8}插值.{0,16}(?:梯形|倒数)',q):
        method = 'trap'
    elif re.search(r'(?:原速率|速率本身|在速率上|在\s*r\s*上).{0,12}线性插值',q):
        method = 'r'
    else:
        method = 'inv'
    try:
        x = [number(cell.rstrip('%').strip())/(100 if '%' in x_head or cell.endswith('%') else 1)
             for cell in x_cells]
        rates = [number(cell) for cell in rate_cells]
        exits = list(dict.fromkeys(number(literal or leading)/(100 if percentage or leading_percentage else 1)
                                   for literal,percentage,leading,leading_percentage in targets))
        if not (exits and all(0<point<=1 for point in exits) and rates and min(rates)>0):
            return None
        feed_ratio = re.findall(r'(?:HCl\s*/\s*C_?2\s*H_?2|\bB\s*/\s*A)\s*=\s*'+value
                                +r'(?:\s*[/：:]\s*'+value+r')?',q,re.I)
        if feed_ratio:
            if len(feed_ratio)!=1:
                return None
            b,a = [number(part or '1') for part in feed_ratio[0]]
            if min(a,b)<=0 or b/a<max(exits):
                return None
        mass_per_second = number(capacity[0][0])*unit_basis(capacity[0][1])[1]
        kg_per_cubic_metre = number(density[0][0])*unit_basis(density[0][1])[1]
        kg_per_mol = number(molar_mass[0][0])*unit_basis(molar_mass[0][1])[1] if molar_mass else .0625
        rate_scale = unit_basis(rate_basis[3])[1]*10.**power
        if min(mass_per_second,kg_per_cubic_metre,kg_per_mol,rate_scale)<=0:
            return None
        fr = mass_per_second/kg_per_mol
        settings = dict(axis='x', start='0', method=method,
                        s=','.join(map(str,x)), r=','.join(map(str,rates)))
        rows = []
        for exit_x in exits:
            integral = tabulated_rate(dict(settings,end=str(exit_x))).values['integral']
            fa = fr/exit_x
            mass = fa*integral/rate_scale
            volume = mass/kg_per_cubic_metre
            if not all(map(math.isfinite,(fr,fa,mass,volume))):
                return None
            rows.append((exit_x,fa,integral,mass,volume))
    except (ArithmeticError,TypeError,ValueError):
        return None

    law = {
        'inv':'对表值的倒数 $1/q$ 作分段线性插值，再按梯形积分。',
        'r':'对表值 $q$ 作分段线性插值，逐段解析积分 $1/q$。',
        'trap':'对表值 $q$ 插值补齐积分端点，再对各节点的 $1/q$ 作梯形积分。',
    }[method]
    units = f'{kg_per_mol*1000:.8g}'
    production_note = '两个转化率均用同一生产能力。' if len(rows)>1 else ''
    lines = [
        '本机独立推导',
        '按题给产物净产量设计。'+production_note+
        f'产物摩尔质量为 {units} g/mol，净产物流量为 {fr:.8g} mol/s。',
        r'\[F_R=\frac{\dot m_R}{M_R},\qquad F_{A0}=\frac{F_R}{X_e}.\]',
        f'设 $q$ 为表中正耗率数值，换到每千克催化剂的速率为每单位表值 {rate_scale:.8g} mol/(s·kg)。'
        f'床层堆积密度为 {kg_per_cubic_metre:.8g} kg/m³。',
        r'\[W=F_{A0}\int_0^{X_e}\frac{\mathrm{d}X}{-r_{A,W}},\qquad V_B=\frac{W}{\rho_B}.\]',
        law,
    ]
    for exit_x,fa,integral,mass,volume in rows:
        lines.append(f'{100*exit_x:.8g}% 转化率 '
                     f'入口 A 为 {fa:.8g} mol/s，表值倒数积分 {integral:.8g}，'
                     f'催化剂质量 {mass:.8g} kg，床层体积 {volume:.8g} m³。')
    lines.append(r'校核 $F_{A0}X_e=F_R$，质量按床层堆积密度折算。依据 [R-RATEBASIS] [R-TABLE]。')
    return '\n'.join(lines)


def chart_question(q):
    concentration=bool(re.search(r'浓度比|c_?a\s*/\s*c_?a_?0',q))
    if not (all(word in q for word in ('像素','转化率')) and re.search(r'纵轴|纵坐标',q)
            and (concentration or re.search(r'剩余分率|未反应分率',q))
            and re.search(r'指定曲线|选定曲线|目标曲线',q)):
        return None
    # Determine the scale of the ordinate, rather than assuming the direction from “半对数”.
    axis=r'纵(?:轴|坐标)(?:\s*(?:明确|标明|已知))?\s*(?:是|为|用|采用)\s*'
    explicit_log=bool(re.search(r'对数纵轴|'+axis+r'对数',q))
    explicit_linear=bool(re.search(r'线性纵轴|'+axis+r'线性',q))
    two_options='半对数' in q and not (explicit_log or explicit_linear)
    if explicit_log and explicit_linear or not (explicit_log or explicit_linear or two_options):
        return None
    kind='direct' if concentration else 'remaining'
    factor=None
    basis_note=''
    if concentration:
        changing=re.search(r'非恒|不恒|(?:非|不)等(?:密度|容)|变密度|变容|变体积|气体膨胀|收缩|'
                           r'(?:体积|流量).{0,8}(?:变化|改变|不恒定)',q)
        constant=re.search(r'恒容|等容|恒密度|等密度|恒体积流量|体积流量恒定',q)
        stated_remaining=re.search(r'(?:标(?:的是|注为)|表示|定义为)\s*剩余分率\s*c_?a\s*/\s*c_?a_?0',q)
        use_stated_basis=stated_remaining and not re.search(r'气相|气体',q)
        known_ratios=re.findall(r'(?:交点处|该点|同一读点|同一截面|该截面|该读点)(?:的)?\s*'
                               r'([qv])\s*/\s*\1_?0\s*=\s*('+NUMBER+r')(?=\s*(?:[,;。！？!?]|$))',q)
        # In a flowing system the conversion is on flow rates; in batch it is on amounts.
        if len(known_ratios)==1:
            symbol,value=known_ratios[0]
            if (symbol=='q' and '间歇' in q) or (symbol=='v' and re.search(r'平推|全混|连续|稳态',q)):
                return None
            factor=number(value)
            require(factor>0,'同一读点的体积或体积流量比必须为正。')
            require(not (constant and not changing and not math.isclose(factor,1)),
                    '所给倍率与恒容或恒体积流量条件冲突。')
            label='流量比 q/q₀' if symbol=='q' else '体积比 V/V₀'
            basis_note=f'在同一读点用{label}={factor:.9g}，X=1−{factor:.9g}(C_A/C_A₀)。'
        elif not known_ratios and (constant or use_stated_basis) and not changing:
            factor=1
            basis_note='在恒容间歇或恒体积流量的条件下，浓度比等于剩余分率，X=1−C_A/C_A₀。'
        else:
            basis_note=('纵轴读出的是浓度比。需要同一读点的流量比或体积比，'
                        '流动反应用 X=1−(q/q₀)(C_A/C_A₀)，间歇反应用 X=1−(V/V₀)(C_A/C_A₀)。')
    anchors=re.findall(r'(?<![a-z0-9_])y\s*=\s*('+NUMBER+r')\s*对应\s*('+NUMBER+r')\s*(%?)(?![.0-9/])',q)
    point=re.findall(r'交点(?:的)?\s*y\s*=\s*('+NUMBER+r')',q)
    errors=re.findall(r'(?:读点误差|像素误差|误差)\s*(?:为|=)?\s*(?:±\s*)?('+NUMBER+r')\s*(?:像素|px)',q)

    def explain(scale,params):
        result=chart_reading(dict(params,scale=scale))
        if concentration:
            values=result.values
            require(values['lower']>=0,'图上浓度比必须非负。')
            if factor is not None:
                x=1-factor*values['value']
                require(-1e-12<=x<=1,'读点的剩余量与流量比或体积比给出了范围外的转化率，请检查口径。')
                values.update(x=max(0,x),x_lower=max(0,1-factor*values['upper']),
                              x_upper=min(1,1-factor*values['lower']))
                if 1-factor*values['upper']<0:
                    result.explanation+='读点误差区间越过零转化率，下限按物理范围取零。'
        result.explanation+=basis_note
        return result

    if not anchors and not point and explicit_log and not explicit_linear and '像素正中' in q:
        midpoint=re.search(r'('+NUMBER+r')\s*(?:和|与|、)\s*('+NUMBER+r')\s*两条(?:网格线|刻度)',q)
        if midpoint:
            params={'kind':kind,'curve':'题设指定曲线','p1':'0','p2':'1','v1':midpoint[1],
                    'v2':midpoint[2],'p':'0.5','dp':'0'}
            correct=explain('log',params)
            if 'x' in correct.values and re.search(r'线性.*偏|误用.*线性',q):
                mistaken=explain('linear',params)
                correct.explanation+=(f'若误按纵轴原值线性插值，X≈{mistaken.values["x"]:.4g}，'
                                      '比正确转化率偏低。')
            return correct
    if len(anchors)!=2 or len(point)!=1 or len(errors)>1:
        return None
    (p1,v1,u1),(p2,v2,u2)=anchors
    v1,v2=(str(number(value)/(100 if unit else 1)) for value,unit in ((v1,u1),(v2,u2)))
    params={'kind':kind,'curve':'题设指定曲线','p1':p1,'p2':p2,'v1':v1,'v2':v2,
            'p':point[0],'dp':errors[0] if errors else '0'}
    if two_options:
        lines=['只给了“半对数图”，还须确认是哪个轴取对数。']
        for label,scale in [('纵轴为对数','log'),('纵轴为线性','linear')]:
            if scale=='log' and min(number(v1),number(v2))<=0:
                lines.append(label+'时，零刻度或负刻度无效。')
                continue
            result=explain(scale,params)
            if 'x' not in result.values:
                lines.append(f'{label}时，浓度比约 {result.values["value"]:.4g}。')
            else:
                label_value='浓度比' if concentration else '剩余分率'
                lines.append(f'{label}时，{label_value}约 {result.values["value"]:.4g}，转化率约 {result.values["x"]:.4g}。')
        if basis_note:
            lines.append(basis_note)
        lines.append('依据 [R-CHART]。')
        return '\n'.join(lines)
    result=explain('log' if explicit_log else 'linear',params)
    if not errors:
        result.explanation+='题干未给读点误差，数值为近似读数。'
    return result.report()


def advanced_question(question):
    """Only convert explicitly bound variables and supported assumptions."""
    if computed := packed_bed_table_question(question):
        return computed
    q=unicodedata.normalize('NFKC',question).lower().replace('−','-')
    if re.search(r'不是等温|有串联|两台|多段|换成|改为|反应热随温度|额外加料',q):
        return None
    from 示踪与动力学推导 import tracer_proof, half_life_proof, net_product_proof, laminar_proof
    for function in (cstr_stability_question,arrhenius_trend_question,candidate_question,local_candidate_question,energy_question,zero_question,table_question,
                     two_point_rate_question,chart_question,laminar_proof,tracer_proof,half_life_proof,net_product_proof):
        try:
            result=function(q)
        except (ValueError,ArithmeticError) as error:
            return '暂不能求得可靠数值。'+str(error)
        if result is not None:
            return result.report() if isinstance(result,Solution) else result
    return None
