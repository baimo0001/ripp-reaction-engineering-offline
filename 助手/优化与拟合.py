"""Fixed-composition temperature optimum, tank allocation and CSTR rate regression."""
from decimal import Decimal
import math
import re
import unicodedata

from 数值工具 import NUMBER, TIME, TIME_IN_SECONDS, line_fit, normalize_numeric_text
from 确定性求解 import Solution, fields, number, require
from 进阶校核 import GAS_CONSTANT


def optimal_temperature(data):
    p=fields(data,'ef er cf cr','lo hi')
    ef,er,cf,cr=(p[k] for k in ('ef','er','cf','cr'))
    require(0<ef<er and min(cf,cr)>0,'本模型要求 0<Ef<Er，两项速率前因子均为正。能量用 J/mol。')
    log_ratio=math.log(cr)-math.log(cf)
    slope_change=log_ratio+math.log(er)-math.log(ef)
    t=(er-ef)/(GAS_CONSTANT*slope_change) if slope_change>0 else math.inf
    if 'lo' in p or 'hi' in p:
        require({'lo','hi'}<=p.keys() and 0<p['lo']<=p['hi'],'请同时给出正的温区上下限 lo、hi（K）。')
        t=max(p['lo'],min(t,p['hi']))
    require(math.isfinite(t),'没有有限的温度最大值，请给定允许的温区。')
    f=math.log(cf)-ef/(GAS_CONSTANT*t)
    r=math.log(cr)-er/(GAS_CONSTANT*t)
    net=math.exp(max(f,r))*(-math.expm1(-abs(f-r)))*(1 if f>=r else -1)
    values=dict(temp_opt=t,net=net)
    if log_ratio>0:
        values['temp_eq']=(er-ef)/(GAS_CONSTANT*log_ratio)
    return Solution(values,'固定组成且正逆速率前因子 Cf、Cr 在考察温区为常数。净速率为 Cf exp(−Ef/RT)−Cr exp(−Er/RT)。'
                    '温度导数的符号由 Ef·vf−Er·vr 决定，内部最大点须由正变负。给定温区时也检查边界。'
                    '平衡则由 vf=vr 求得。net 与输入的两项速率前因子同单位。',
                    '[V5.1-17] 反应工程5.1.pdf PDF 第 15–17 页；[T05-07] 作业答案.pdf 第 6 页')


def reversible_pressure_temperature_evidence(question):
    """Optimize the reversible pressure law on an explicitly bounded temperature range."""
    q = normalize_numeric_text(question)
    if not (all(word in q for word in ('理想气体','等摩尔','无初始产物','无惰性','恒总压','固定转化率'))
            and re.search(r'允许|温区|温度范围',q) and re.search(r'峰温|驻点|最优温度',q)):
        return None
    if re.search(r'非理想|不等摩尔|非等摩尔|有初始产物|有惰性物|压降|变总压|非恒总压|副反应|'
                 r'实际过程.*换热|连续投料|液相|恒容',q):
        return None
    scheme = re.findall(r'(?<![a-z\d_+])([a-z])\s*\+\s*([a-z])\s*(?:⇌|↔|⇄|<=>)\s*([a-z])(?![a-z\d_+]|\s*\+)',q)
    if len(scheme)!=1 or len(set(scheme[0]))!=3:
        return None
    a,b,r = scheme[0]
    pa,pb,pr = (r'p_?'+item for item in (a,b,r))
    rate = (r'(?:^|[^a-z0-9_])r(?:_?'+a+r')?\s*=\s*k\s*\(\s*'+pa+r'\s*[·*]?\s*'+pb
            +r'\s*-\s*'+pr+r'\s*/\s*k_?p\s*\)')
    if not re.search(rate,q):
        return None
    value = r'('+NUMBER+r')'
    exponential = value+r'\s*(?:[·*]\s*)?exp\s*\(\s*'+value+r'\s*k?\s*/\s*t\s*\)'
    pressure_units = {'pa':1,'kpa':1000,'mpa':1e6}
    pressure_unit = r'(mpa|kpa|pa)'
    law_units = re.findall(r'分压\s*(?:均)?\s*(?:用|以|单位为)\s*'+pressure_unit+r'\b',q)
    forward_terms = re.findall(r'(?<![a-z0-9_])k\s*=\s*'+exponential,q)
    equilibrium_terms = re.findall(r'(?<![a-z0-9_])k_?p\s*=\s*'+exponential+
                                  r'\s*'+pressure_unit+r'\s*\^?\s*-1(?!\d)',q)
    pressure = re.findall(r'恒总压\s*(?:为|=)?\s*'+value+r'\s*'+pressure_unit+r'\b',q)
    converted = re.findall(r'(?<![a-z\d_])x\s*=\s*'+value+r'\s*(%?)(?=\s*(?:时|下|[,;。!?]|$))',q)
    window = re.findall(r'(?:允许|温区|温度范围)(?:为|在|[:=])?\s*'+value+r'\s*k?\s*[-–—~至到]\s*'+value+r'\s*k\b',q)
    if any(len(items)!=1 for items in (forward_terms,equilibrium_terms,law_units,pressure,converted,window)):
        return None
    law_unit = law_units[0]
    if equilibrium_terms[0][2]!=law_unit:
        return None
    try:
        k0,forward_term = map(number,forward_terms[0])
        equilibrium0,equilibrium_term = map(number,equilibrium_terms[0][:2])
        pressure_in_law = number(pressure[0][0])*pressure_units[pressure[0][1]]/pressure_units[law_unit]
        x = number(converted[0][0])/(100 if converted[0][1] else 1)
        lower,upper = map(number,window[0])
        e_forward = -forward_term
        if not (min(k0,e_forward,equilibrium0,equilibrium_term,pressure_in_law,lower)>0 and lower<=upper and 0<x<1):
            return None
        a_pressure = pressure_in_law*(1-x)/(2-x)
        r_pressure = pressure_in_law*x/(2-x)
        if not math.isclose(2*a_pressure+r_pressure,pressure_in_law,rel_tol=4e-12):
            return None
        forward = k0*a_pressure*a_pressure
        backward = k0*r_pressure/equilibrium0
        er = e_forward+equilibrium_term
        settings = dict(ef=e_forward*GAS_CONSTANT,er=er*GAS_CONSTANT,cf=forward,cr=backward,lo=lower,hi=upper)
        result = optimal_temperature({key:f'{item:.17g}' for key,item in settings.items()}).values
        log_ratio = math.log(backward)-math.log(forward)
        log_peak = log_ratio+math.log(er)-math.log(e_forward)
        peak = equilibrium_term/log_peak if log_peak>0 else None
    except (ValueError,ArithmeticError):
        return None
    a,b,r = a.upper(),b.upper(),r.upper()
    peak_text = f'无约束峰温 {peak:.10g} K。' if peak is not None else '无有限正温度驻点。'
    eq = result.get('temp_eq')
    equilibrium_text = f'固定组成的平衡温度 {eq:.10g} K。' if eq is not None else '此固定组成无有限的正平衡温度。'
    net = result['net']
    direction='为正' if net>0 else '为负' if net<0 else '为零'
    basis = {'pa':'Pa','kpa':'kPa','mpa':'MPa'}[law_unit]
    return (f'以总进料 2 mol 中的 1 mol {a} 为基准，等摩尔起始且无惰性，'
            f'p_{a}=p_{b}=P(1−X)/(2−X)，p_{r}=PX/(2−X)。固定 X 时这些分压不随试算温度改变。'
            f'写 r=C_f exp(−{e_forward:.10g}/T)−C_r exp(−{er:.10g}/T)，'
            f'C_f=k₀ p_{a}p_{b}，C_r=k₀p_{r}/K₀。'
            f'驻点满足 {e_forward:.10g} C_f={er:.10g} C_r exp(−{equilibrium_term:.10g}/T)。'
            '温度导数的符号由此等式两边之差确定，右边随温度升高而增，内部驻点为峰。'
            f'平衡条件 C_f=C_r exp(−{equilibrium_term:.10g}/T)。'
            f'在 X={x:.10g}，p_{a}=p_{b}={a_pressure:.10g} {basis}，p_{r}={r_pressure:.10g} {basis}，三者和等于总压。'
            +peak_text+equilibrium_text+
            f'允许区间 {lower:.10g}–{upper:.10g} K 的最优温度 T={result["temp_opt"]:.10g} K，'
            f'净速率={net:.10g}（按题给 k 配套的速率单位），方向{direction}。')


def two_tanks(data):
    p=fields(data,'n c0 k x','q')
    n,c,k,x=(p[v] for v in ('n','c0','k','x'))
    require(n>=0 and min(c,k,p.get('q',1))>0 and 0<=x<1,'要求 n≥0、浓度与速率常数和流量为正，0≤X<1。')
    scale=k*c**(n-1)
    if n==0:
        values={'tau':x/scale}
        notes='零级时总空时与两级分配无关。'
    else:
        lo,hi=0.,x
        for _ in range(75):
            z=(lo+hi)/2
            sign=math.log1p((n-1)*z)-(n+1)*math.log1p(-z)+n*math.log1p(-x)
            if sign<0:
                lo=z
            else:
                hi=z
        z=(lo+hi)/2
        first=z/(scale*(1-z)**n)
        second=(x-z)/(scale*(1-x)**n)
        values=dict(x_1=z,tau_1=first,tau_2=second,tau=first+second)
        notes='总空时对中间转化率 z 的导数在最小点换号，满足 [1+(n−1)z]/(1−z)^(n+1)=(1−X)^(-n)。'
    if 'q' in p:
        values['v']=p['q']*values['tau']
    return Solution(values,'同温恒密度、单一不可逆幂律、两台可分配容积的串联全混釜。每级用出口速率；τ总=τ₁+τ₂。'
                    +notes+'各级空时用 min。','[V3.3-19] 反应工程3.3.pdf 第 19 页')


def series_tank_bypass_evidence(question):
    """Check a first-order, two-tank series with an unreacted common-feed bypass."""
    q = normalize_numeric_text(question)
    if not (all(word in q for word in ('稳态','旁路','理想','混合','半衰期'))
            and re.search(r'一级|一阶',q) and re.search(r'恒密度|等密度',q)
            and re.search(r'恒温|等温',q) and re.search(r'(?:两|二|2)个?[^。;]{0,12}(?:全混釜|cstr)',q)
            and re.search(r'串联|依次流过',q) and re.search(r'入口浓度相同|同一进料',q)
            and re.search(r'旁路[^。;]{0,12}不(?:反应|发生衰减)',q)):
        return None
    if re.search(r'非恒|非等|非稳|非一级|旁路有反应|回流|侧向加料|副反应|改换温度|两级速率常数不同',q):
        return None
    value = r'('+NUMBER+r')\s*'
    volume = r'(m\^?3|l)'
    assign = r'\s*(?:为|=|:)?\s*'
    lifetime = re.findall(r'半衰期'+assign+value+TIME,q)
    flow = re.findall(r'总(?:入口)?体积流量'+assign+value+volume+r'\s*/\s*'+TIME,q)
    volumes = re.findall(r'容积(?:分别)?'+assign+value+r'(?:和|、|与|,)\s*'+value+volume,q)
    fixed = re.findall(r'总容积(?:保持|固定|不变为)'+assign+value+volume,q)
    bypass = re.findall(value+r'%\s*(?:完全)?旁路',q)
    targets = re.findall(value+r'%\s*(?:的)?(?:整体|总)去除率',q)
    if any(len(column)!=1 for column in (lifetime,flow,volumes,fixed,bypass,targets)):
        return None
    scales = {'m3':1, 'm^3':1, 'l':.001}
    try:
        life, life_unit = lifetime[0]
        half_life = number(life)
        q_total, q_unit, q_time = flow[0]
        total_flow = number(q_total)*scales[q_unit]*TIME_IN_SECONDS[life_unit]/TIME_IN_SECONDS[q_time]
        v1, v2, v_unit = volumes[0]
        v1,v2 = [number(cell)*scales[v_unit] for cell in (v1,v2)]
        v_sum, v_sum_unit = fixed[0]
        v_sum = number(v_sum)*scales[v_sum_unit]
        fraction, target = [number(column[0])/100 for column in (bypass,targets)]
        if (half_life<=0 or total_flow<=0 or min(v1,v2)<0 or v_sum<=0 or not 0<=fraction<1
                or not 0<=target<=1 or not math.isclose(v_sum,v1+v2,rel_tol=1e-8)):
            return None
        k = math.log(2)/half_life
        q_active = (1-fraction)*total_flow
        alpha = k/q_active

        def mixed_remaining(first, second):
            return fraction+(1-fraction)/(1+alpha*first)/(1+alpha*second)

        result = mixed_remaining(v1,v2)
        equal = mixed_remaining(v_sum/2,v_sum/2)
        limit = 1-fraction
        attainable = Decimal(bypass[0])+Decimal(targets[0])<100
        if not all(map(math.isfinite,(result,equal,k,alpha))) or not fraction<=equal<=result+1e-12<=1+1e-12:
            return None
    except (ValueError, ArithmeticError):
        return None
    return (f'一级衰减 k=ln(2)/t_½={k:.10g} {life_unit}⁻¹。'
            f'旁路分率 β={fraction:.10g}，串联主路流量 Q_s=(1−β)Q={q_active:.10g} m³/{life_unit}。'
            '按每釜稳态衡算 Q_s(C_{j−1}−C_j)=VkC_j。混合出口用总进料作分母，'
            f'未衰减分率 Y=β+(1−β)/[(1+kV₁/Q_s)(1+kV₂/Q_s)]={result:.10g}。'
            '固定 V₁+V₂ 时，两个因子的乘积只通过正系数乘 V₁V₂ 改变。'
            f'V₁V₂=[(V₁+V₂)²−(V₁−V₂)²]/4，在两釜相等时最大，V₁=V₂={v_sum/2:.10g} m³，'
            f'最小未衰减分率 Y_min={equal:.10g}。'
            f'增加总容积时，主路残余仍为正。总体去除率小于极限 1−β={limit:.10g}，'
            f'目标 {target:.8g} {"可用足够的总容积满足" if attainable else "不能靠增加总容积达到"}。')


def equal_tank_design(data):
    """Use each tank's outlet rate to work backwards from the final conversion."""
    p=fields(data,'n c0 k q x tanks')
    order,c0,k,flow,target,tanks=(p[name] for name in ('n','c0','k','q','x','tanks'))
    require(order>=0 and min(c0,k,flow)>0 and 0<=target<1 and tanks.is_integer() and 1<=tanks<=1000,
            '需要非负级数、正的 C₀、k、q，0≤X<1，釜数为 1 到 1000 的整数。')
    count=int(tanks)
    rate_scale=k*c0**(order-1)
    minimum_rate=(1-target)**order
    require(rate_scale>0 and math.isfinite(rate_scale) and minimum_rate>0,'速率的量级超出数值范围。')
    lo,hi=0.0,target/(count*minimum_rate)
    require(math.isfinite(hi),'单釜空时超出数值范围。')

    def inlet_conversion(damkohler):
        conversion=target
        for _ in range(count):
            conversion-=damkohler*(1-conversion)**order
            if conversion<=0:
                break
        return conversion

    # Higher trial volume always decreases the reconstructed upstream conversion.
    for _ in range(128):
        trial=lo+(hi-lo)/2
        if trial==lo or trial==hi:
            break
        if inlet_conversion(trial)>0:
            lo=trial
        else:
            hi=trial
    da=lo+(hi-lo)/2
    levels=[target]
    for _ in range(count):
        last=levels[-1]
        levels.append(last-da*(1-last)**order)
    require(abs(levels[-1])<=1e-9*target,'反推入口转化率未闭合，请检查参数量级。')
    stage_tau=da/rate_scale
    stage_v=flow*stage_tau
    values=dict(stage_tau=stage_tau,stage_v=stage_v,v=count*stage_v)
    values.update({f'x_stage_{i}':x for i,x in enumerate(reversed(levels[:-1]),1)})
    return Solution(values,
        '等温恒密度、单一不可逆幂律、等容稳态全混釜串联。各转化率以全系统入口 A 为基准。'
        '每级用出口速率，物料衡算给出 X_(i−1)=X_i−(V_单釜/q)k C_A0^(n−1)(1−X_i)^n。'
        '从目标转化率往上游递推，调整单釜体积至入口 X₀=0，并以各釜的共同体积求总量。',
        '[R-EQUALDESIGN] 王学谦等，吉首大学学报（自然科学版），2016，37(1)，25–27 页')


def autocatalytic_stage(inlet, da):
    """Stable CSTR outlet product fraction for the rate k*C_A*C_product."""
    if da<=1:
        denominator=1-da+math.hypot(1-da,2*math.sqrt(da*inlet))
        return 2*inlet/denominator if denominator else 0.0
    shift=1-1/da
    return (shift+math.hypot(shift,2*math.sqrt(inlet/da)))/2


def isothermal_autocatalytic_stability_evidence(question):
    """Enumerate the physical roots of the one-state autocatalytic CSTR balance."""
    q = normalize_numeric_text(question)
    if not (re.search(r'恒密度|等密度',q) and re.search(r'恒温|等温',q)
            and re.search(r'(?:单台|单个|一台)\s*(?:全混(?:釜|流)?|cstr)',q)
            and re.search(r'a\s*\+\s*p\s*(?:→|->)\s*2\s*p\b',q)
            and re.search(r'k\s*c_?a\s*c_?p\b',q)
            and re.search(r'c_?a\s*\+\s*c_?p[^。;]{0,16}(?:恒定且相等|恒定并相等)',q)
            and re.search(r'p\s*=\s*c_?p\s*/\s*\(\s*c_?a\s*\+\s*c_?p\s*\)',q)
            and re.search(r's\s*(?:是|为|表示)\s*进料的?\s*p\b',q)):
        return None
    if re.search(r'非等温|非恒|变密度|反应热|换热|回流|并联|串联|副反应|稀释流股|脉冲加料',q):
        return None
    damkohler = re.findall(r'\bda\s*=\s*(?:k\s*\(\s*c_?a\s*\+\s*c_?p\s*\)\s*τ\s*=\s*)?('+NUMBER+r')',q)
    seeds = list(dict.fromkeys(re.findall(r'\bs\s*=\s*('+NUMBER+r')',q)))
    if len(damkohler)!=1 or not seeds:
        return None
    try:
        da = number(damkohler[0])
        inlets = list(dict.fromkeys(map(number,seeds)))
        if da<0 or min(inlets)<0 or max(inlets)>1:
            return None
        states = []
        for inlet in inlets:
            if inlet==0 and da==1:
                states.append('s=0 时只有 p=0。斜率为 0，直接由 dp/du=−p² 得物理域右侧局部渐近稳定。')
            elif inlet==0 and da>1:
                high = autocatalytic_stage(0,da)
                states.append(f's=0 时 p=0（斜率 {da-1:.10g}，对正方向扰动不稳定），'
                              f'p=1−1/Da={high:.10g}（斜率 {1-da:.10g}，局部渐近稳定）。')
            else:
                root = autocatalytic_stage(inlet,da)
                slope = -math.hypot(da-1,2*math.sqrt(da)*math.sqrt(inlet))
                if not 0<=root<=1+1e-12:
                    return None
                states.append(f's={inlet:.10g} 时唯一物理解 p={min(root,1):.10g}，'
                              f'斜率 {slope:.10g}，局部渐近稳定。')
    except (ValueError,ArithmeticError):
        return None
    return ('令 C_T=C_A+C_P 及 u=t/τ。P 的进出料项是 (C_P,feed−C_P)/τ，净生成项是 k C_A C_P。'
            '以固定 C_T 归一，得 dp/du=f(p)=s−p+Da·p(1−p)，f′(p)=Da−1−2Da·p。'
            '联立 f(p)=0 与 0≤p≤1。Da>0 时根为 (Da−1±√[(Da−1)²+4Da·s])/(2Da)，Da=0 时 p=s。'
            +''.join(states)
            +'精确 s=0 且 p(0)=0 时，进料与反应源均为零，始终保持 p=0。')


def autocatalytic_layers(count, per_tank_da, inlet):
    """Optimize a series of layers whose capacities sum to count equal CSTRs."""
    require(1<=count<=1000 and math.isfinite(count*per_tank_da)
            and per_tank_da>0 and 0<=inlet<1,'釜数、单釜 Damköhler 数或进料产品分率超出范围。')
    best=[inlet]
    width=[0]
    for used in range(1,count+1):
        candidate=((autocatalytic_stage(best[used-size],size*per_tank_da),size)
                   for size in range(used,0,-1))
        value,size=max(candidate,key=lambda pair:pair[0])
        best.append(value)
        width.append(size)
    sizes=[]
    left=count
    while left:
        size=width[left]
        previous=best[left-size]
        current=best[left]
        da=size*per_tank_da
        require(previous-1e-12<=current<=1+1e-12
                and abs(current-previous-da*current*(1-current))<=1e-10*max(1,da),
                '串联级间物料衡算未闭合。')
        sizes.append(size)
        left-=size
    conversion=(best[-1]-inlet)/(1-inlet)
    parallel=(autocatalytic_stage(inlet,count*per_tank_da)-inlet)/(1-inlet)
    return sizes[::-1],conversion,parallel


def autocatalytic_layer_evidence(question):
    """Verify topology optimization on an explicitly sized, equal-flow cascade."""
    q=unicodedata.normalize('NFKC',question).lower().replace('−','-')
    if not (all(word in q for word in ('自催化','全混','并联','串联','等流'))
            and re.search(r'恒密度|等密度|恒体积流量',q) and re.search(r'最大|最优',q)):
        return None
    if re.search(r'非恒密度|非等密度|不等流|变密度|回流|补加|排出一部分|平推流|多重反应',q):
        return None
    scheme=re.findall(r'(?<![a-z\d+])([a-z])\s*(?:→|->)\s*([a-z])(?![a-z\d+])',q)
    if len(scheme)!=1 or scheme[0][0]==scheme[0][1]:
        return None
    a,p=scheme[0]
    rate=re.findall(r'-r_?'+a+r'\s*=\s*('+NUMBER+r')\s*[·*]?\s*c_?'+a+r'\s*[·*]?\s*c_?'+p+
                    r'\s+kmol\s*/\s*\(m\^?3\s*[·*]\s*'+TIME+r'\)',q)
    flow=re.findall(r'总(?:进料(?:体积流量)?|体积流量|流量)\s*(?:为|=|:)?\s*('+NUMBER+r')'+
                    r'\s*m\^?3\s*/\s*'+TIME,q)
    tank=re.findall(r'(\d+|[一二两三四五六七八九十])\s*(?:台|个)\s*(?:相同的|等容积)?全混(?:釜|流反应器)'
                    r'\s*(?:各(?:为)?|每台(?:有效)?容积(?:为)?)\s*('+NUMBER+r')\s*m\^?3(?!\s*/)',q)
    concentrations=[re.findall(r'(?<![a-z0-9_])c_?'+species+r'_?0\s*=\s*('+NUMBER+r')'+
                               r'\s*kmol\s*/\s*m\^?3',q) for species in (a,p)]
    if len(rate)!=1 or len(flow)!=1 or len(tank)!=1 or len(concentrations[0])!=1:
        return None
    no_product=bool(re.search(r'(?:入口|进料)\s*(?:无|不含)\s*'+p+r'(?![a-z\d])',q))
    if no_product:
        if concentrations[1] or not re.search(r'成功启动|稳定反应(?:支路|分支)|取(?:正|非零)根',q):
            return None
        concentrations[1].append('0')
    if len(concentrations[1])!=1:
        return None
    try:
        count,volume=tank[0]
        count=int(count) if count.isascii() else '一二三四五六七八九十'.index(count.replace('两','二'))+1
        a0,p0=(number(item[0]) for item in concentrations)
        require(a0>0 and p0>=0 and number(volume)>0 and number(flow[0][0])>0,
                '进料浓度、体积或流量不符合要求。')
        if p0==0 and not re.search(r'成功启动|稳定反应(?:支路|分支)|取(?:正|非零)根',q):
            return None
        total=a0+p0
        da=number(rate[0][0])*number(volume)*total/number(flow[0][0])
        da*=TIME_IN_SECONDS[flow[0][1]]/TIME_IN_SECONDS[rate[0][1]]
        sizes,conversion,parallel=autocatalytic_layers(count,da,p0/total)
    except (ValueError,ArithmeticError):
        return None
    group=' → '.join(str(size) for size in sizes)
    return (f'{a.upper()}→{p.upper()} 一比一守恒，令 z=C_{p.upper()}/(C_{a.upper()}+C_{p.upper()})。'
            f'单釜按总流量定义的 D={da:.10g}。m 台等流量并联组成一级，用出口浓度列'
            ' z_out−z_in=mD·z_out(1−z_out)，按题设启动状态取物理稳定分支。'
            '对固定 m，出口 z 随入口 z 单调增加。因此令 B(i) 为 i 台可达最大出口 z，'
            '取 B(i)=max₁≤m≤i φ_m(B(i−m))，φ_m 是上述一级出口映射。'
            f'由 X=(z−z₀)/(1−z₀)，从上游到下游最优并联组为 {group}，'
            f'总转化率 {conversion:.10g}；全部并联转化率 {parallel:.10g}。')


def autocatalytic_combination_evidence(question):
    """Compute the minimum space time for unrestricted CSTR and PFR order."""
    q = normalize_numeric_text(question).replace('∶',':')
    if not (all(term in q for term in ('等温','自催化','串联','逆速率'))
            and re.search(r'恒定体积流量|恒体积流量|恒密度|等密度',q)
            and re.search(r'(?:一|1)\s*(?:只|台|座|个)\s*(?:理想)?(?:全混釜|cstr)',q)
            and re.search(r'(?:一|1)\s*(?:段|根|台|个)\s*(?:理想)?(?:平推管|平推流|pfr)',q)
            and re.search(r'任选.{0,5}次序|任意.{0,5}次序|次序.{0,5}不限',q)
            and re.search(r'最(?:小|短).{0,6}空时',q)):
        return None
    if re.search(r'非等温|非恒|变温|变密度|变流量|级间(?:补加|抽出)|回流|带循环|并联|'
                 r'不可选|固定顺序|副反应|反应可逆|非自催化|普通速率|压降',q):
        return None

    steps = re.findall(r'(?<![a-z\d_+.])([a-z])\s*\+\s*([a-z])\s*(?:→|->)\s*2\s*\2(?![a-z\d_+]|\s*\+)',q)
    if len(steps)!=1 or steps[0][0]==steps[0][1]:
        return None
    a,p = steps[0]
    ca,cp = r'c_?'+a, r'c_?'+p
    if not re.search(r'-r_?'+a+r'\s*=\s*k\s*[·*]?\s*(?:'+ca+r'\s*[·*]?\s*'+cp+'|'+cp+r'\s*[·*]?\s*'+ca+r')(?![a-z\d_^])',q):
        return None

    concentration = r'\s*(' + NUMBER + r')\s*kmol\s*/\s*m\^?3(?=\s*[,;。!?、]|$)'
    ratio = re.findall(r'(?:进料|入口)\s*'+a+r'\s*(?:与|和|[/:])\s*'+p
                       +r'\s*(?:的)?(?:物质的量之比|摩尔比|浓度比)?\s*(?:是|为|=)?\s*'
                       +r'('+NUMBER+r')\s*:\s*('+NUMBER+r')',q)
    total = re.findall(r'(?:'+ca+r'\s*\+\s*'+cp+'|'+cp+r'\s*\+\s*'+ca+r')\s*(?:=|为)'+concentration,q)
    target = re.findall(r'(?:目标|出口|最终)\s*'+cp+r'\s*(?:=|为)'+concentration,q)
    kinetics = re.findall(r'(?<![a-z0-9_])k\s*=\s*('+NUMBER+r')\s*m\^?3\s*/\s*'
                          r'\(\s*kmol\s*[·*]\s*'+TIME+r'\s*\)',q)
    if any(len(data)!=1 for data in (ratio,total,target,kinetics)):
        return None

    try:
        a_in,p_in = map(number,ratio[0])
        c_total,c_target,k = map(number,(total[0],target[0],kinetics[0][0]))
        unit = kinetics[0][1]
        if not (a_in>0 and p_in>0 and 0<c_target<c_total and k>0):
            return None
        z_in,z_out = p_in/(a_in+p_in),c_target/c_total
        rate_scale = k*c_total
        if not (0<z_in<z_out<1 and math.isfinite(rate_scale)):
            return None
        middle = min(max(.5,z_in),z_out)
        cstr = (middle-z_in)/(rate_scale*middle*(1-middle))
        pfr = (math.log1p((z_out-middle)/middle)+math.log1p(-middle)-math.log1p(-z_out))/rate_scale
        seconds = (cstr+pfr)*TIME_IN_SECONDS[unit]
        if not all(map(math.isfinite,(cstr,pfr,seconds))):
            return None
    except (ValueError,ArithmeticError):
        return None

    if z_out<=.5:
        arrangement = '最优极限仅用全混。若要求两段均为正空时，则只有下确界。'
    elif z_in>=.5:
        arrangement = '最优极限仅用平推。若要求两段均为正空时，则只有下确界。'
    else:
        arrangement = '最优先全混到 z=0.5，再平推到目标。'
    a,p = a.upper(),p.upper()
    return (f'一比一净消耗和生成给恒量 C_T=C_{a}+C_{p}，按进料比得 '
            f'C_{a}0={(1-z_in)*c_total:.10g}、C_{p}0={z_in*c_total:.10g} kmol/m³。'
            f'取 z=C_{p}/C_T，入口 z={z_in:.10g}、目标 z={z_out:.10g}，'
            f'A 的目标转化率 {(z_out-z_in)/(1-z_in):.10g}。'
            '单位 z 的平推耗时 g(z)=1/[k C_T z(1−z)]，全混段在 [z₁,z₂] 内用同一高度 g(z₂)。'
            'g 在 z=0.5 前递减、之后递增。全混段上任一点 z<0.5 的高度至少为 g(0.5)，'
            '在 z≥0.5 的高度至少为 g(z)。平推取 g(z)，因此跨峰时用全混实现前段下界、用平推实现后段下界。'
            '若全程在峰前，任意分段高度都 ≥ g(z_out)；若全程在峰后，任意分段高度都 ≥ g(z)。'
            f'{arrangement}C_{p},切换={middle*c_total:.10g} kmol/m³。'
            f'全混按矩形求 {cstr:.10g} {unit}；平推以 ln[z/(1−z)]/(k C_T) 计算端点差，'
            f'得 {pfr:.10g} {unit}。最少总空时 τ_min={seconds:.10g} s（{cstr+pfr:.10g} {unit}）。')


def batch_capacity_evidence(question):
    """Reconstruct one batch from the net product requirement and conversion."""
    q=unicodedata.normalize('NFKC',question).lower().replace('−','-')
    if not ('间歇' in q and '辅助时间' in q and re.search(r'日均|每日|每天|日产',q)
            and re.search(r'连续排批|长期日均|平均生产能力',q)):
        return None
    if re.search(r'副反应|选择性|溶剂|稀释|整批|整数批|间歇进料|分离损失率|装料后加料',q):
        return None
    compact=re.sub(r'\s*([+→])\s*',r'\1',q).replace('->','→')
    term=r'\d*[a-z]'
    side=term+r'(?:\+'+term+r')*'
    scheme=re.findall(r'(?<![a-z\d+])('+side+r')\s*→\s*('+side+r')(?![a-z\d+])',compact)
    if len(scheme)!=1:
        return None
    reactants,products=(list(re.finditer(r'(\d*)([a-z])',part)) for part in scheme[0])
    if len(reactants)!=2:
        return None
    a,b,r=reactants[0][2],reactants[1][2],products[0][2]
    if len({a,b,r})!=3:
        return None
    sep=r'\s*[,、和及]\s*'
    ratio=re.findall(r'(?<![a-z\d])'+a+r'\s*:\s*'+b+r'\s*=\s*('+NUMBER+r')\s*:\s*('+NUMBER+r')'+
                     r'(?=\s*(?:的|投料|装料|[,。;]|$))',q)
    masses=re.findall(r'(?<![a-z\d])'+a+sep+b+sep+r+r'\s*(?:的)?摩尔质量\s*(?:依次)?(?:为|是|=|:)\s*'
                      r'('+NUMBER+r')'+sep+r'('+NUMBER+r')'+sep+r'('+NUMBER+r')\s*kg\s*/\s*kmol',q)
    daily=re.findall(r'(?:日均|每天|每日|日产)\s*(?:产出|生产|产量)?\s*'+r+r'\s*(?:为|=|:)?\s*('+NUMBER+r')\s*kg\b',q)
    operation=re.findall(r'(?<![a-z\d])'+a+r'\s*(?:的)?\s*(?:转化率)?\s*(?:达到|达|为|=)?\s*('+NUMBER+
                         r')\s*(%)?\s*(?:转化)?\s*(?:需要|需|耗时)\s*('+NUMBER+r')\s*'+TIME,q)
    auxiliary=re.findall(r'('+NUMBER+r')\s*'+TIME+r'\s*(?:的)?辅助时间',q)
    auxiliary+=re.findall(r'辅助时间\s*(?:为|=|:)?\s*('+NUMBER+r')\s*'+TIME,q)
    density=re.findall(r'(?:混合物|装料|物料)密度\s*(?:为|=|:)?\s*('+NUMBER+r')\s*kg\s*/\s*m\^?3',q)
    filling=re.findall(r'装(?:填|料)系数\s*(?:为|=|:)?\s*('+NUMBER+r')\s*(%?)',q)
    fields=(ratio,masses,daily,operation,auxiliary,density,filling)
    if any(len(field)!=1 for field in fields):
        return None
    try:
        a_coeff,b_coeff=(int(term[1] or 1) for term in reactants)
        r_coeff=int(products[0][1] or 1)
        ratio_a,ratio_b=(number(x) for x in ratio[0])
        ma,mb,mr=(number(x) for x in masses[0])
        pct,pct_unit,duration,time_unit=operation[0]
        aux,aux_unit=auxiliary[0]
        conversion=number(pct)/(100 if pct_unit else 1)
        fill=number(filling[0][0])/(100 if filling[0][1] else 1)
        batch_seconds=number(duration)*TIME_IN_SECONDS[time_unit]+number(aux)*TIME_IN_SECONDS[aux_unit]
        rho=number(density[0])
        target=number(daily[0])
        require(min(a_coeff,b_coeff,r_coeff,ratio_a,ratio_b,ma,mb,mr,rho,target)>0
                and 0<conversion<=1 and 0<fill<=1 and number(duration)>0 and number(aux)>=0,
                '批次计算需要正的产量、时间和物性，以及有效分率。')
        product_per_batch=target/mr*batch_seconds/86400
        a_feed=product_per_batch*a_coeff/r_coeff/conversion
        b_feed=a_feed*ratio_b/ratio_a
        require(b_feed>=.999999999*product_per_batch*b_coeff/r_coeff,
                f'{b.upper()} 的进料不足以达到指定转化率。')
        liquid=(a_feed*ma+b_feed*mb)/rho
        vessel=liquid/fill
        require(0<liquid<=vessel<math.inf,'装料或几何体积超出计算范围。')
    except (ValueError,ArithmeticError):
        return None
    return (f'完整批次周期 {batch_seconds/60:.10g} min，日均批次 {86400/batch_seconds:.10g}。'
            f'单批产品 {r.upper()} 为 {product_per_batch:.10g} kmol。'
            f'单批 {a.upper()} 的进料=产品物质的量×({a_coeff}/{r_coeff})÷X_{a.upper()}'
            f'={a_feed:.10g} kmol，{b.upper()} 进料按装料摩尔比得 {b_feed:.10g} kmol。'
            f'液体装料体积=(n_{a.upper()}M_{a.upper()}+n_{b.upper()}M_{b.upper()})/ρ={liquid:.10g} m³，'
            f'几何体积=液体装料体积/装填系数={vessel:.10g} m³。'
            '产量对应已反应量，批次数和反应物投料按各自基准计算。')


def two_reactant_fit_evidence(question):
    """Check a single-variable concentration fit for the A+B second-order hypothesis."""
    q = normalize_numeric_text(question)
    if not (all(term in q for term in ('间歇','恒容','液相'))
            and re.search(r'等计量|一对一',q)
            and re.search(r'各(?:为)?一级|分别(?:为)?一级|一阶各一',q)
            and re.search(r'一元(?:线性)?趋势线|一元(?:线性)?回归|单变量线性',q)):
        return None
    if re.search(r'非恒容|非等温|变温|多温|变容|[不非]等计量|副反应|并行|多元|半间歇|回流|补料|连续(?:进料|出料)',q):
        return None
    column = r'('+NUMBER+r'(?:\s*[、,]\s*'+NUMBER+r')+)(?=\s*(?:[;。、,\n]|$))'
    introduction = r'\s*(?:为|依次|=|:)\s*'
    times = re.findall(r'(?<![a-z_])t\s*/\s*\(?\s*'+TIME+r'\s*\)?'+introduction+column,q)
    c_unit = r'((?:kmol|mmol|mol)\s*/\s*(?:m\^?3|l))'
    concentrations = [re.findall(r'(?<![a-z0-9_])c_?'+species+r'\s*/\s*\(\s*'+c_unit+r'\s*\)'
                                 +introduction+column,q) for species in ('a','b')]
    if len(times)!=1 or any(len(matches)!=1 for matches in concentrations):
        return None
    units = {re.sub(r'\s|\^','',matches[0][0]) for matches in concentrations}
    if len(units)!=1:
        return None
    unit = units.pop().replace('m3','m³').replace('/l','/L')
    mol_unit,volume_unit = unit.split('/')
    time_unit = times[0][0]
    try:
        time,left,right = ([number(value.strip()) for value in re.split(r'[,、]',text)]
                           for text in (times[0][1],*(values[0][1] for values in concentrations)))
        if not (len(time)==len(left)==len(right)>=3 and time[0]>=0 and min(*left,*right)>0
                and all(b>a for a,b in zip(time,time[1:]))
                and all(b<=a for values in (left,right) for a,b in zip(values,values[1:]))):
            return None
        gaps = [a-b for a,b in zip(left,right)]
        offset = math.fsum(gaps)/len(gaps)
        scale = max(*left,*right)
        if max(abs(gap-offset) for gap in gaps)>2e-9*scale:
            return None
        if all(abs(gap)<=1e-12*min(a,b) for gap,a,b in zip(gaps,left,right)):
            derivation = '两反应物等浓时取 Y=1/C_A，dY/dt=k。'
            transformed = [1/a for a in left]
        else:
            if not offset:
                return None
            derivation = (f'两反应物差 Δ=C_A−C_B={offset:.10g} {unit}。二者各一级时同为 −dC/dt=kC_AC_B，'
                          '故 dln(C_A/C_B)/dt=kΔ，取 Y=ln(C_A/C_B)/Δ。')
            logarithms = [math.log1p(gap/b) if abs(gap)<.25*b else math.log(a)-math.log(b)
                          for gap,a,b in zip(gaps,left,right)]
            transformed = [logarithm/offset for logarithm in logarithms]
        k,b,r_squared = line_fit(time,transformed)
        if r_squared is None or k<=0 or not all(map(math.isfinite,(k,b,r_squared))):
            return None
    except (ValueError,ArithmeticError):
        return None
    return (derivation+'Excel 散点图用 t 作横轴，Y 作纵轴，对正浓度的实测点加带截距的一元线性趋势线。'
            f'Y 列为 '+ '、'.join(f'{value:.9g}' for value in transformed)+f' {volume_unit}/{mol_unit}。'
            f'斜率 k={k:.10g} {volume_unit}/({mol_unit}·{time_unit})，截距 {b:.10g} {volume_unit}/{mol_unit}，'
            f'R²={r_squared:.8g}。此线性检验针对两反应物各一级的假设，拟合度高时支持在实测区间采用该式。'
            '坐标变换需要两种浓度均大于零，完全耗尽状态不加入趋势线。')


def reversible_pressure_fit_evidence(question):
    """Fit two pressure-basis constants from one closed, isothermal transient."""
    q = normalize_numeric_text(question)
    if not (all(word in q for word in ('间歇','初始','平衡分压','分压','理想气体'))
            and re.search(r'恒温|等温',q) and re.search(r'恒容|刚性',q)
            and re.search(r'一元(?:线性)?趋势线|一元(?:线性)?回归',q)
            and re.search(r'含截距|带截距|保留截距',q)):
        return None
    if re.search(r'非等温|非恒|非理想|变温|变容|有进气|半间歇|副反应|并行|多元|'
                 r'过原点|无截距|不同温度|逐步加料|总压代替分压',q):
        return None

    coefficient = r'(\d+(?:\.\d+)?)?'
    schemes = re.findall(r'(?<![a-z\d_+.])'+coefficient+r'\s*([a-z])\s*(?:⇌|↔|⇄|<=>)\s*'+
                         coefficient+r'\s*([a-z])(?![a-z\d_+.]|\s*\+)',q)
    if len(schemes)!=1:
        return None
    a_amount,a,p_amount,p = schemes[0]
    if a==p or not re.search(r'初始\s*(?:只含|仅含|只有)\s*(?:理想气体|气体)?\s*'+a+r'(?![a-z\d_]|\s*[、+]\s*[a-z]\b)',q):
        return None
    kinetic = (r'-\s*dp_?'+a+r'\s*/\s*dt\s*=\s*k_?f\s*[·*]?\s*p_?'+a+
               r'\s*-\s*k_?r\s*[·*]?\s*p_?'+p+r'\s*(?=[,;。!?]|$)')
    if not re.search(kinetic,q):
        return None

    table = r'('+NUMBER+r'(?:\s*[,、]\s*'+NUMBER+r')+)(?=\s*[,;。!?]|$)'
    prefix = r'\s*(?:依次)?\s*(?:为|=|:)\s*'
    t = re.findall(r'(?<![a-z\d_])t\s*/\s*'+TIME+prefix+table,q)
    p_units = {'pa':1,'kpa':1000,'mpa':1e6,'bar':1e5,'atm':101325}
    pressure_unit = r'(mpa|kpa|pa|bar|atm)'
    partial = re.findall(r'p_?'+a+r'\s*/\s*'+pressure_unit+prefix+table,q)
    eq = re.findall(r'平衡分压\s*(?:p_?'+a+r'e\s*)?'+prefix+r'('+NUMBER+r')\s*'+pressure_unit+
                    r'(?=\s*[,;。!?]|$)',q)
    goal = re.findall(r'(?<![a-z\d_])'+a+r'\s*(?:的)?转化(?:率)?\s*(?:为|达(?:到)?|=)?\s*'
                      r'('+NUMBER+r')\s*(%?)\s*(?:的)?(?:时间|时刻)',q)
    if len(t)!=1 or len(partial)!=1 or len(eq)!=1 or len(goal)>1:
        return None

    try:
        elapsed,pressures = ([number(item.strip()) for item in re.split(r'[,、]',series)]
                             for series in (t[0][1],partial[0][1]))
        floor = number(eq[0][0])*p_units[eq[0][1]]/p_units[partial[0][0]]
        a_stoich,p_stoich = (number(value or '1') for value in (a_amount,p_amount))
        if (len(elapsed)!=len(pressures) or len(elapsed)<3 or elapsed[0]!=0
                or any(after<=before for before,after in zip(elapsed,elapsed[1:]))
                or min(a_stoich,p_stoich,floor)<=0 or min(pressures)<=floor):
            return None
        ratio = p_stoich/a_stoich
        slope,intercept,r_squared = line_fit(elapsed,[-math.log(value-floor) for value in pressures])
        if not (slope>0 and all(map(math.isfinite,(slope,intercept,ratio)))):
            return None
        p0 = pressures[0]
        fraction = floor/p0
        k_forward = slope*(1-fraction)
        k_backward = slope*fraction/ratio
        if not math.isclose(k_forward*floor,k_backward*ratio*(p0-floor),rel_tol=4e-12):
            return None
    except (ValueError,ArithmeticError):
        return None

    a,p = a.upper(),p.upper()
    unit = t[0][0]
    pressure_units = {'pa':'Pa','kpa':'kPa','mpa':'MPa','bar':'bar','atm':'atm'}
    pressure_name = pressure_units[partial[0][0]]
    fit_quality = f'，R²={r_squared:.8g}' if r_squared is not None else ''
    explanation = (
        f'刚性等温，分压与各组分摩尔数成正比。初始无 {p}，计量给 '
        f'p_{p}=ν(p_{a}0−p_{a})，ν={ratio:.10g}。将其代入题给经验净耗率，'
        f'得 −dp_{a}/dt=(k_f+νk_r)p_{a}−νk_r p_{a}0。'
        f'平衡点 p_{a}e={floor:.10g} {pressure_name}，满足 k_f p_{a}e=νk_r(p_{a}0−p_{a}e)。'
        f'所以 p_{a}(t)=p_{a}e+(p_{a}0−p_{a}e)exp(−mt)，其中 m=k_f+νk_r。'
        f'Excel 一元趋势线取 t（{unit}）和 Y=−ln[(p_{a}−p_{a}e)/(1 {pressure_name})]。'
        f'由 {len(elapsed)} 个有限观测点得到 m={slope:.10g} {unit}⁻¹、截距 b={intercept:.10g}'+fit_quality+'。'
        f'于是 k_f={k_forward:.10g} {unit}⁻¹，k_r={k_backward:.10g} {unit}⁻¹。'
        'ν 来自计量关系，压差速率式的两个压力指数由题给动力学规定。'
    )
    if not goal:
        return explanation
    target = number(goal[0][0])/(100 if goal[0][1] else 1)
    if not 0<=target<=1:
        return None
    xeq = 1-fraction
    if math.isclose(target,xeq,rel_tol=0,abs_tol=1e-12):
        return explanation+f'所求 X={target:.10g} 是渐近平衡值，有限时间不能达到。'
    if target>xeq:
        return explanation+f'平衡转化率仅为 {xeq:.10g}，指定 X={target:.10g} 不可达。'
    duration = -math.log1p(-target/xeq)/slope
    if not math.isfinite(duration):
        return None
    return explanation+(f'由实测初压 p_{a}0={p0:.10g} {pressure_name} 作初值，'
                        f'X={target:.10g} 时 t=−ln(1−X/X_e)/m={duration:.10g} {unit}。')


def half_life_pressure_evidence(question):
    """Infer only the overall order from constant-composition half-life data."""
    q = normalize_numeric_text(question)
    if not (all(term in q for term in ('理想气体','恒容','间歇','半衰期','总级数','幂律'))
            and re.search(r'恒温|等温',q) and '不可逆' in q
            and re.search(r'等计量|相同计量',q) and re.search(r'等摩尔|等物质的量',q)
            and re.search(r'一元(?:线性)?趋势线|一元(?:线性)?回归',q)):
        return None
    if re.search(r'非恒|[不非]等温|非理想|不等摩尔|[不非]等计量|副反应|半间歇|不同温度|改变投料比|多元|'
                 r'惰性|稀释气|初始组成(?:变化|改变|不同)',q):
        return None
    readings = r'('+NUMBER+r'(?:\s*[,、]\s*'+NUMBER+r')+)(?=\s*(?:[,;。\n]|$))'
    prefix = r'\s*(?:依次)?\s*(?:为|=|:)\s*'
    pressures = re.findall(r'初始总压\s*/\s*(kpa|mpa|pa|bar|atm)'+prefix+readings,q)
    half_lives = re.findall(r'半衰期\s*/\s*'+TIME+prefix+readings,q)
    if len(pressures)!=1 or len(half_lives)!=1:
        return None
    try:
        x,y = ([math.log(number(text.strip())) for text in re.split(r'[,、]',series)]
               for series in (pressures[0][1],half_lives[0][1]))
        if len(x)!=len(y) or len(x)<3 or len(set(x))!=len(x):
            return None
        slope,intercept,r_squared = line_fit(x,y)
        if not all(map(math.isfinite,(slope,intercept))):
            return None
    except (ArithmeticError,ValueError):
        return None
    fit_note = f'，R²={r_squared:.8g}' if r_squared is not None else '，半衰期对数恒定时 R² 无定义'
    pressure_unit = {'kpa':'kPa','mpa':'MPa','pa':'Pa','bar':'bar','atm':'atm'}[pressures[0][0]]
    time_unit = half_lives[0][0]
    table = ''
    if len(x)<=12:
        x_axis = '、'.join(f'{value:.9g}' for value in x)
        y_axis = '、'.join(f'{value:.9g}' for value in y)
        table = f'沿用原表行序，X 列为 {x_axis}，Y 列为 {y_axis}。'
    return ('恒温恒容下等计量、等摩尔进料使 C_A=C_B，幂律可化为 −dC_A/dt=kC_A^n。'
            '半衰期由 ∫从 C_A0/2 到 C_A0 dC/(kC^n) 给出，变元 u=C/C_A0 后得到 t₁/₂∝C_A0^(1−n)，'
            '其中 n=1 时等于 ln 2/k。由初始分压 p_A0=y_A0P₀ 得 C_A0=y_A0P₀/(RT)。各组温度和初始摩尔分率相同，C_A0∝P₀。'
            f'Excel 一元趋势线取横轴 X=ln[P₀/(1 {pressure_unit})]，纵轴 Y=ln[t₁/₂/(1 {time_unit})]。'
            +table+f'用未舍入值拟合，斜率 m={slope:.10g}、截距 b={intercept:.10g}{fit_note}，'
            f'总级数 n=1−m={1-slope:.10g}。改变两轴原始单位只改截距。等摩尔路径只能检验合并后的浓度指数 n=α+β，不能单独识别 A 和 B 的各自级数。')


def initial_adsorption_fit_evidence(question):
    """Fit a one-site saturation model to a positive initial-rate pressure table."""
    q=normalize_numeric_text(question)
    if not (all(term in q for term in ('均匀位点','分子吸附','快平衡','空位','初速'))
            and re.search(r'产物分压(?:均)?(?:为|=)零|产物分压(?:均)?=0',q)
            and re.search(r'速率(?:正比|成正比)于覆盖度',q)
            and re.search(r'空位[^。;]{0,12}(?:近似不变|近似为常数)',q)
            and re.search(r'一元(?:线性)?趋势线|一元线性回归',q)):
        return None
    if re.search(r'多种位点|非均匀位点|位点不均|解离吸附|产物分压非零|不同温度|非等温|多元回归|强制过原点',q):
        return None
    data=r'('+NUMBER+r'(?:\s*[,、]\s*'+NUMBER+r')+)(?=\s*(?:[,;。!?]|$))'
    given=r'\s*(?:(?:\d+|[一二三四五六七八九十]+)点\s*)?(?:为|=|:)\s*'
    pressure_cols=re.findall(r'\bp_?[a-z]\s*/\s*(mpa|kpa|pa|bar|atm)'+given+data,q)
    rate_cols=re.findall(r'\br_?0\s*/\s*\[([^\]\n]{1,44})\]'+given+data,q)
    if len(pressure_cols)!=1 or len(rate_cols)!=1:
        return None
    units={'pa':'Pa','kpa':'kPa','mpa':'MPa','atm':'atm','bar':'bar'}
    pressure_unit=units[pressure_cols[0][0]]
    rate_unit=rate_cols[0][0]
    if not re.fullmatch(r'(?:kmol|mol|mmol)\s*/\s*\(\s*(?:kg|g)(?:_?cat)?\s*[·*]\s*'+TIME+r'\s*\)',rate_unit):
        return None
    try:
        pressures,rates=([number(cell.strip()) for cell in re.split(r'[,、]',values)]
                        for values in (pressure_cols[0][1],rate_cols[0][1]))
        if len(pressures)!=len(rates) or len(pressures)<3 or len(set(pressures))!=len(pressures) or min(pressures+rates)<=0:
            return None
        use_p_over_r=bool(re.search(r'\bp(?:_?[a-z])?\s*/\s*r_?0\s*(?:作纵轴|为纵轴|对)',q))
        if use_p_over_r:
            abscissa,ordinate=pressures,[p/r for p,r in zip(pressures,rates)]
            axis='p_A/r₀ 对 p_A'
        else:
            abscissa,ordinate=[1/p for p in pressures],[1/r for r in rates]
            axis='1/r₀ 对 1/p_A'
        m,b,r_squared=line_fit(abscissa,ordinate)
        if not (m>0 and b>0 and r_squared is not None and all(map(math.isfinite,(m,b,r_squared)))):
            return None
        kinetic=1/(m if use_p_over_r else b)
        adsorption=m/b if use_p_over_r else b/m
        origin=math.fsum(p*r for p,r in zip(pressures,rates))/math.fsum(p*p for p in pressures)
        errors=tuple(math.fsum((f(p)-r)**2 for p,r in zip(pressures,rates))
                     for f in (lambda p:kinetic*(adsorption*p)/(1+adsorption*p),lambda p:origin*p))
        if not all(map(math.isfinite,(kinetic,adsorption,origin,*errors))):
            return None
    except (ArithmeticError,ValueError):
        return None
    if math.isclose(*errors,rel_tol=.01,abs_tol=1e-14):
        note='两条预测的原速率误差接近。'
    elif errors[0]<errors[1]:
        note='在实测区间，快平衡覆盖度模型的误差较小。'
    else:
        note='在实测区间，近似恒空位的线性形式误差较小。'
    line=('p_A/r₀=(1/k)p_A+1/(kK_A)' if use_p_over_r else '1/r₀=1/k+[1/(kK_A)](1/p_A)')
    return ('初始没有产物占位，单一分子吸附的快平衡给 θ_A=K_A p_A θ_*。'
            '位点守恒 θ_*+θ_A=1，因此表面速率正比于覆盖度时 r₀=kK_A p_A/(1+K_A p_A)。'
            f'改写为 {line}，Excel 散点图加带截距一元趋势线，取 {axis}，'
            f'使用全部 {len(pressures)} 组数据得斜率 m={m:.10g}、截距 b={b:.10g}、R²={r_squared:.8g}。'
            f'其中 k={kinetic:.10g} {rate_unit}，K_A={adsorption:.10g} {pressure_unit}⁻¹。'
            f'在吸附限速且空位近似不变时 r₀=k′p_A，过原点拟合的 k′={origin:.10g} {rate_unit}/{pressure_unit}。'
            f'两模型按原速率比较的平方残差分别为 {errors[0]:.9g}、{errors[1]:.9g}。'+note+
            '快平衡覆盖度模型在大分压下趋于 k，近似恒空位模型保持线性。实验支持与数据相符的形式，机理唯一性还需其他工况检验。')


def fit_tank(data):
    require(set(data)=={'q','v','cin','cout','unit'},'输入各次实验的 q、cin、cout，共用有效体积 v 和浓度单位 unit。')
    unit=data['unit'].lower()
    require(unit in ('mol/l','mmol/l'),'浓度统一用 mol/L 或 mmol/L。')
    v=number(data['v'])
    q,cin,cout=([number(s) for s in data[key].split(',')] for key in ('q','cin','cout'))
    require(len(q)==len(cin)==len(cout) and len(q)>=2 and v>0,'各实验列须等长且至少两组，釜容积须为正。')
    require(all(f>0 and a>b>0 for f,a,b in zip(q,cin,cout)), '需正流量、正出口浓度且入口浓度高于出口。')
    rates=[f*(a-b)/v for f,a,b in zip(q,cin,cout)]
    n,b,r2=line_fit([math.log(c) for c in cout],[math.log(r) for r in rates])
    values=dict(n=n,k=math.exp(b),intercept=b)
    if r2 is not None:
        values['r2']=r2
    return Solution(values,'同温稳态全混、恒体积流量。逐组算 −r_A=q(C_in−C_out)/V，得到 '
                    +', '.join(f'{r:.8g}' for r in rates)+f' {unit}/min。'
                    '将 ln C_out 作横轴、ln(−r_A) 作纵轴做带截距一元趋势线。'
                    f'在实测范围按 −r_A=k C_A^n 拟合，k 的单位为 ({unit})^(1−n)/min。',
                    '反应工程3.1.pdf PDF 第 20–23 页；反应工程2.1.pdf PDF 第 12–16 页')
