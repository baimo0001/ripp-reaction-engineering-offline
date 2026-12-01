"""Conservation and scaling proofs for inlet pulses, half lives and net selectivity."""
import math
import re
import unicodedata
from 数值工具 import NUMBER, TIME, TIME_IN_SECONDS, calculate, normalize_numeric_text
from 确定性求解 import Solution, fields, flow_model, number, require, tracer
from 草稿校核 import normalized_units, unit_basis


LAMINAR_BALANCE=(
    '充分发展的等密度圆管层流，忽略轴向和径向扩散，示踪剂入口浓度在截面上均匀。'
    '以 τ=V/q 计，u(r)=2ū[1−(r/R)²]，t(r)=τ/{2[1−(r/R)²]}，最快到达时间为 τ/2。'
    '对 t≥τ/2，令 r_t 满足 t(r_t)=t。用圆环通量 2πr·u(r)dr 对 0 到 r_t 积分，'
    '除以总流量得 F(t)=1−(τ/2t)²；求导得 E(t)=τ²/(2t³)。t<τ/2 时两式均为零。'
    '用 θ=t/τ 表示时，F(θ)=1−1/(4θ²)、E_θ(θ)=τE(t)=1/(2θ³)，适用于 θ≥1/2。'
    'F(∞)=1，∫tE(t)dt=τ，∫t²E(t)dt 对数发散，理想模型的方差发散。'
)
LAMINAR_SOURCE='[R-LAMINAR] 用户提供的课后答案参考.pdf，附件3-9，PDF 第 38 页'


def laminar_tracer(data):
    p=fields(data,'tau t')
    tau,time=p['tau'],p['t']
    require(tau>0 and time>=0,'平均停留时间须为正，读点时间须非负，均用 min。')
    first=tau/2
    if time==0 or time<first:
        e=f=0.0
    else:
        fraction=first/time
        e=2*fraction*fraction/time
        f=(1-fraction)*(1+fraction)
    return Solution(dict(first_arrival=first,e_t=e,f_t=f,finite_variance=0),LAMINAR_BALANCE,LAMINAR_SOURCE)


def laminar_proof(q):
    if (all(term in q for term in ('圆管','层流','停留时间'))
            and re.search(r'充分发展|抛物线',q) and re.search(r'(?:无|忽略|不计).{0,5}径向扩散|忽略扩散',q)
            and re.search(r'(?:无|忽略|不计)轴向扩散|(?:无|忽略|不计)轴向(?:和|与|、)径向扩散|忽略扩散',q)
            and re.search(r'推导|写出|什么式',q)
            and not re.search(r'考虑.{0,8}扩散|扩散不能忽略|给定|=\s*\d|非圆|非充分|不均匀|非均匀|径向混合',q)):
        return LAMINAR_BALANCE+'依据 '+LAMINAR_SOURCE+'。'
    return None


def blend_moments(data):
    require(set(data) == {'q', 'mean', 'var'}, '输入支路流量 q、平均停留时间 mean、方差 var，各列顺序一致。')
    flow, means, variances = ([number(x) for x in data[k].split(',')] for k in ('q','mean','var'))
    require(len(flow) == len(means) == len(variances) and len(flow)>=2, '各列等长，至少两条支路。')
    require(min(flow)>0 and min(means)>=0 and min(variances)>=0, '支路流量必须为正，均值和方差非负。')
    total=math.fsum(flow)
    weights=[value/total for value in flow]
    mean=math.fsum(w*m for w,m in zip(weights,means))
    within=math.fsum(w*v for w,v in zip(weights,variances))
    between=math.fsum(w*(m-mean)**2 for w,m in zip(weights,means))
    return Solution(dict(mean=mean,variance=within+between,within=within,between=between),
                    '各支路稳态、注入相同的入口浓度脉冲且示踪剂守恒。流量权重 wᵢ=qᵢ/Σq；总出口 E=ΣwᵢEᵢ。'
                    '所以 μ=Σwᵢμᵢ。把 (t−μ)² 展开，各支路自身中心一阶矩为零，得到 '
                    'σ²=Σwᵢσᵢ²+Σwᵢ(μᵢ−μ)²。within、between 分别为两项，时间单位沿用输入。',
                    '[R-RTD] 反应工程4.1.pdf 停留时间分布及其矩')


STEP_VALUES = '('+NUMBER+r'(?:\s*[、,]\s*'+NUMBER+r')+)(?=\s*(?:[,;。]|测得|\n|$))'


def tracer_columns(q):
    times = re.findall(r'(?<![a-z_])t\s*/\s*'+TIME+r'\s*(?:为|=|:)\s*'+STEP_VALUES,q)
    column = r'(?:(?<![a-z_])c(?:_?out)?\s*/\s*\([^()\n]+\)\s*(?:为|=|:)\s*|(?:相对)?出口示踪浓度\s*(?:为|=|:)?\s*)'
    readings = re.findall(column+STEP_VALUES,q)
    if len(times)!=1 or len(readings)!=1:
        return None
    unit, time_values = times[0]
    t, c = ([number(value.strip()) for value in re.split(r'[、,]',column)]
            for column in (time_values,readings[0]))
    return unit,t,c


def encode_tracer(t, values, ordinate):
    return {'t': ','.join(format(x,'.17g') for x in t),
            ordinate: ','.join(format(x,'.17g') for x in values)}


def ideal_step_evidence(question):
    """Compute step responses for ideal vessels at the same stated V and Q."""
    q = normalize_numeric_text(question)
    if not (re.search(r'理想(?:平推流|活塞流|\s*pfr)',q)
            and re.search(r'理想(?:全混(?:釜|流)?|\s*cstr)',q)
            and re.search(r'初始无示踪(?:物|剂)?|初始示踪(?:物|剂)浓度(?:为|=)(?:0|零)',q)
            and re.search(r'(?:从|自)\s*t\s*=\s*0\s*(?:起|开始)',q)
            and re.search(r'持续|恒速|恒定',q) and '惰性示踪' in q):
        return None
    if re.search(r'脉冲|脉动|(?:示踪|注入).{0,12}(?:停止|中断|结束|衰减)|吸附|非理想|'
                 r'串联|并联|回流|曲线|变(?:体积)?流量|变化(?:的)?流量|流量(?:变化|不恒定)|不可忽略',q):
        return None
    volume_unit = r'(m\^?3|ml|l)'
    basis = r'\s*(?:为|是|=|:)?\s*('+NUMBER+r')\s*'
    volumes = re.findall(r'有效(?:容积|体积)'+basis+volume_unit+r'(?![a-z0-9]|\s*/)',q)
    flows = re.findall(r'(?:液体\s*(?:以|按)|(?:液体)?体积流量)'+basis+volume_unit+r'\s*/\s*'+TIME,q)
    rates = re.findall(r'(?:持续(?:以|按)|恒速(?:以|按)?|恒定(?:以|按)?|示踪(?:物|剂)摩尔流率)'
                       +basis+r'(mol|mmol|kmol)\s*/\s*'+TIME,q)
    times = re.findall(r'(?<![a-z\d.])('+NUMBER+r')\s*'+TIME+r'\s*(?:时|后)',q)
    if any(len(values)!=1 for values in (volumes,flows,rates,times)):
        return None
    volumes_si = {'m3':1, 'm^3':1, 'l':.001, 'ml':1e-6}
    amounts_si = {'mol':1, 'mmol':.001, 'kmol':1000}
    volume = float(volumes[0][0])*volumes_si[volumes[0][1]]
    flow = float(flows[0][0])*volumes_si[flows[0][1]]/TIME_IN_SECONDS[flows[0][2]]
    rate = float(rates[0][0])*amounts_si[rates[0][1]]/TIME_IN_SECONDS[rates[0][2]]
    value, unit = times[0]
    time = float(value)*TIME_IN_SECONDS[unit]
    if min(volume,flow,rate)<=0 or time<0 or not all(map(math.isfinite,(volume,flow,rate,time))):
        return None
    space_time, inlet = volume/flow,rate/flow
    if not (math.isfinite(space_time) and space_time>0 and math.isfinite(inlet)):
        return None
    mixed = -inlet*math.expm1(-time/space_time)
    if math.isclose(time,space_time,rel_tol=1e-12):
        plug = f'恰在阶跃面，左极限为 0，右极限为 {inlet:.10g} mol/m³，取值由阶跃约定确定'
    else:
        plug = f'{(inlet if time>space_time else 0):.10g} mol/m³'
    return (f'入口摩尔流率除以液体体积流量，C_in={inlet:.10g} mol/m³。'
            f'空时 τ=V/Q={space_time/TIME_IN_SECONDS[unit]:.10g} {unit}。'
            '理想平推流 C_out(t)=C_in(t−τ)，t<τ 时为零，t>τ 时等于阶跃后的入口浓度。'
            '理想全混釜 V dC/dt=Q(C_in−C)，初值为零，C_out=C_in[1−exp(−t/τ)]。'
            f'在 t={float(value):.10g} {unit} 时，平推出口为 {plug}，全混出口为 {mixed:.10g} mol/m³。')


def delayed_rectangular_tracer_evidence(question):
    """Deduce the response of an explicitly supplied delayed first-order step."""
    q = normalize_numeric_text(question)
    if not ('线性时不变' in q and re.search(r'恒流|恒定流量|固定流量|流量恒定|恒体积流量', q)
            and re.search(r'单位(?:浓度|幅值)[^。;]{0,10}(?:注入|示踪输入)', q)
            and re.search(r'其余(?:时间)?(?:入口|输入)(?:浓度)?(?:均)?(?:为|=)(?:零|0)', q)):
        return None
    if re.search(r'时变系统|非线性|流量变化|变流量|非恒流|周期|多次注入|吸附|衰减损失|背景浓度非零', q):
        return None

    value = r'('+NUMBER+r')'
    call = r'f\s*\(\s*t\s*\)\s*=\s*'
    at_time = r'\s*\(\s*t\s*'
    intervals = re.findall(call+r'0'+at_time+r'<\s*'+value+r'\s*'+TIME+r'\s*\)'
                           r'\s*[,、;]?\s*'+call+r'1\s*-\s*exp\s*([\[(])\s*-\s*\(\s*t\s*-\s*'
                           +value+r'\s*\)\s*/\s*'+value+r'\s*([\])])'+at_time
                           +r'(?:>=|≥)\s*'+value+r'\s*'+TIME+r'\s*\)', q)
    starts = re.findall(r'(?:从|自)\s*t\s*=\s*'+value+r'\s*(?:'+TIME+r'\s*)?(?:起|开始)', q)
    durations = re.findall(value+r'\s*'+TIME+r'\s*后(?:关掉|关闭|停止(?:注入|输入)?)', q)
    sample_points = re.findall(r'\bt\s*=\s*'+value+r'\s*'+TIME+r'\s*(?:时|的)', q)
    if any(len(items)!=1 for items in (intervals, starts, durations, sample_points)):
        return None

    delay, unit, opening, offset, tau, closing, join, join_unit = intervals[0]
    if (opening, closing) not in (('[', ']'), ('(', ')')):
        return None
    duration, duration_unit = durations[0]
    time, time_unit = sample_points[0]
    start, start_unit = starts[0]
    try:
        unit_factor = TIME_IN_SECONDS[unit]
        delay, offset, tau = map(number, (delay, offset, tau))
        join = number(join)*TIME_IN_SECONDS[join_unit]/unit_factor
        start = number(start)*TIME_IN_SECONDS[start_unit or unit]/unit_factor
        duration = number(duration)*TIME_IN_SECONDS[duration_unit]/unit_factor
        time = number(time)*TIME_IN_SECONDS[time_unit]/unit_factor
    except ValueError:
        return None
    if (min(delay, start, time)<0 or tau<=0 or duration<=0
            or not math.isclose(delay, offset, rel_tol=1e-12)
            or not math.isclose(delay, join, rel_tol=1e-12)):
        return None
    arrival = start+delay
    end = arrival+duration
    if not all(map(math.isfinite, (start, time, end))):
        return None
    peak = -math.expm1(-duration/tau)
    if time<end:
        concentration = -math.expm1(-max(0.,time-arrival)/tau)
    else:
        concentration = peak*math.exp(-(time-end)/tau)
    return (f'时间统一用 {unit}。设起点 t₀={start:.10g}，注入时长 L={duration:.10g}，'
            f'延迟 d={delay:.10g}，指数时标 τ={tau:.10g}。入口是 u(t−t₀)−u(t−t₀−L)，'
            '线性时不变给 y(t)=F(t−t₀)−F(t−t₀−L)。令 a=t₀+d、b=a+L，'
            't<a 时 y=0，a≤t<b 时 y=1−exp[−(t−a)/τ]，'
            't≥b 时 y=(1−exp(−L/τ))exp[−(t−b)/τ]。'
            f'中段严格递增，尾段严格递减。峰值时刻 t={end:.10g} {unit}，'
            f'峰值 y={peak:.10g}。在题给观测时刻 t={time:.10g} {unit}，y={concentration:.10g}。'
            '设积分上限 M。把两项各平移积分，利用 F 在非正时间为零，差为 '
            '∫_{M−t₀−L}^{M−t₀} F(v)dv。'
            f'因 F(v)→1 且区间长度恒为 L，极限即总面积 {duration:.10g} {unit}。')


def closed_dispersion_evidence(question):
    """Invert the normalized RTD variance for closed axial-dispersion boundaries."""
    q = normalize_numeric_text(question)
    if not (re.search(r'闭式.{0,3}闭式|两端闭式|闭式边界',q)
            and re.search(r'轴向(?:扩散|弥散)',q) and re.search(r'恒体积流量|恒密度|等密度',q)
            and re.search(r'恒温|等温',q) and all(term in q for term in ('一级','不可逆','pe','转化率'))):
        return None
    if re.search(r'开式|非恒|非等温|非一级|变温|变流量|变密度|回流|对流边界未知|只知道有量纲|'
                 r'(?:不求|无需|不必求|不计算).{0,9}转化率',q):
        return None
    variance = re.findall(r'σ_?θ\s*\^?\s*2\s*(?:=|为|:)\s*('+NUMBER+r')\s*(?=[,;。！？!?]|$)',q)
    space = re.findall(r'(?:τ|空时)\s*(?:=|为|:)\s*('+NUMBER+r')\s*'+TIME+r'(?!\s*[-/⁻]|[a-z\d])',q)
    rates = re.findall(r'(?<![a-z\d_])k\s*=\s*('+NUMBER+r')\s*'+TIME+r'\s*\^?\s*-1(?!\d)',q)
    if any(len(found)!=1 for found in (variance,space,rates)):
        return None

    def moment(pe):
        if pe < .03:
            return math.fsum(2*(-pe)**i/math.factorial(i+2) for i in range(7))
        return (2/pe)*(1+math.expm1(-pe)/pe)

    try:
        v = number(variance[0])
        tau = number(space[0][0])*TIME_IN_SECONDS[space[0][1]]
        k = number(rates[0][0])/TIME_IN_SECONDS[rates[0][1]]
        if not (0<v<1 and tau>0 and k>=0):
            return None
        lo,hi = 0.0,2/v
        if not math.isfinite(hi):
            return None
        for _ in range(96):
            middle = lo+(hi-lo)/2
            if moment(middle)>v:
                lo = middle
            else:
                hi = middle
        pe = lo+(hi-lo)/2
        da = tau*k
        conversion = flow_model('闭式',dict(pe=str(pe),da=str(da))).values['x']
        if not math.isclose(moment(pe),v,rel_tol=2e-11):
            return None
        alpha = math.sqrt(1+4*(da/pe))
    except (ArithmeticError,ValueError):
        return None
    return ('闭式—闭式的对比方差 v=(2/Pe)[1−(1−exp(−Pe))/Pe]。'
            f'该式等于 2∫₀¹(1−u)exp(−Pe·u)du，随 Pe 递减。由 v={v:.10g} 反算 Pe={pe:.10g}。'
            f'令 z=x/L，Da=kτ={da:.10g}，物料衡算 Pe⁻¹C″−C′−Da·C=0。'
            '入口 C(0)−C′(0)/Pe=C_feed；出口 C′(1)=0。'
            f'特征量 α=√(1+4Da/Pe)={alpha:.10g}。'
            '同一组边界给 C_out/C_feed=4α exp[(1−α)Pe/2]/[(1+α)²−(1−α)²exp(−αPe)]。'
            f'故 X=1−C_out/C_feed={conversion:.10g}。')


def stopped_tank_evidence(question):
    """Connect a measured CSTR steady state to a closed first-order transient."""
    q = normalize_numeric_text(question)
    if not ('稳态' in q and '液相' in q and '一级' in q and '不可逆' in q
            and re.search(r'全混|\bcstr\b',q) and re.search(r'恒密度|等密度|恒容',q)
            and re.search(r'(?:同时|一并)(?:切断|停止|关闭)(?:出料和进料|进料和出料|进出料)',q)
            and re.search(r'温度[^。；,]{0,10}(?:维持原状|保持不变)|始终(?:等温|恒温)|前后温度一致',q)
            and re.search(r'(?:原|停机前)(?:的)?进料浓度为基准',q)):
        return None
    if re.search(r'非稳态|非一级|(?<!不)可逆|非恒|变容|非等温|搅拌停止|更换物料|泄漏|旁路|回流|'
                 r'副反应|串联|并行|蒸发',q):
        return None
    value = r'\s*(?:是|为|=|:)?\s*('+NUMBER+r')\s*'
    volume_unit = r'(m\^?3|l)'
    volumes = re.findall(r'(?:有效)?(?:体积|容积)'+value+volume_unit+r'(?!\s*/|[a-z\d])',q)
    flows = re.findall(r'(?:体积流量|流量)'+value+volume_unit+r'\s*/\s*'+TIME,q)
    inlets = re.findall(r'入口\s*c_?a_?0'+value+r'((?:mmol|kmol|mol)\s*/\s*(?:m\^?3|l))',q)
    xs = re.findall(r'(?:原稳态|停机前|切断前)\s*a?\s*(?:的)?\s*转化率'+value+r'(%?)(?=\s*(?:[,;。!?、]|$))',q)
    holds = re.findall(r'(?<![a-z\d.])('+NUMBER+r')\s*'+TIME+r'\s*后(?:刚|立即|才)?(?:恢复|重新启动)',q)
    if any(len(column)!=1 for column in (volumes,flows,inlets,xs,holds)):
        return None
    scales = {'m3':1,'m^3':1,'l':.001}
    flow, flow_unit, flow_time = flows[0]
    tank,tank_unit = volumes[0]
    time,duration_unit = holds[0]
    c0,concentration_unit = inlets[0]
    literal,percent = xs[0]
    try:
        q_si = number(flow)*scales[flow_unit]/TIME_IN_SECONDS[flow_time]
        volume = number(tank)*scales[tank_unit]
        initial = number(c0)
        elapsed = number(time)
        x = number(literal)/(100 if percent else 1)
        if min(q_si,volume,initial)<=0 or not 0<x<1 or elapsed<0:
            return None
        before = initial*(1-x)
        k = (q_si/volume)*(x/(1-x))*TIME_IN_SECONDS[duration_unit]
        exponent = k*elapsed
        after = before*math.exp(-exponent)
        final_conversion = -math.expm1(math.log1p(-x)-exponent)
        if not all(map(math.isfinite,(k,after,final_conversion))):
            return None
    except (ValueError,ArithmeticError):
        return None
    unit = re.sub(r'\s|\^','',concentration_unit).replace('m3','m³').replace('/l','/L')
    return (f'切断前稳态 Q(C_A0−C_A1)=Vk C_A1，C_A1=C_A0(1−X₁)={before:.10g} {unit}，'
            f'据此求 k={k:.10g} {duration_unit}⁻¹。切断后无进出料，釜体积不变，'
            'dC_A/dt=−kC_A，初值为刚切断时的 C_A1。'
            f'恢复瞬间 C_A=C_A1 exp(−kt)={after:.10g} {unit}。'
            f'以原进料浓度作基准，X=1−C_A/C_A0={final_conversion:.10g}，即 {final_conversion:.8%}。')


def step_tracer_evidence(question):
    """Compute independent moments when the task fixes the table and interpolation."""
    q = unicodedata.normalize('NFKC',question).lower().replace('−','-')
    if not ('阶跃' in q and '示踪' in q and '平台' in q
            and re.search(r'(?<![非不])(?:恒流量|恒定流量|恒体积流量|流量恒定)',q)
            and re.search(r'线性插值|分段线性',q)):
        return None
    if re.search(r'非恒|变流量|流量(?:随|变化|不恒定)|漏尾|截尾|未.*(?:到|达).*平台|缺.*平台|'
                 r'脉冲|梯形|右端点|左端点|另[一两]|多条(?:响应|曲线)',q):
        return None

    try:
        columns = tracer_columns(q)
        if not columns:
            return None
        unit,t,c = columns
        if len(t)!=len(c) or len(c)<3 or min(c)<0 or c[-1]!=c[-2] or c[0]==c[-1]:
            return None
        if c[0] != 0 and re.search(r'从(?:零|0)(?:浓度)?(?:跃变|升高|变到)|从零浓度',q):
            return None
        f = [(value-c[0])/(c[-1]-c[0]) for value in c]
        moments = tracer('阶跃',encode_tracer(t,f,'f')).values
        density = [(f1-f0)/(b-a) for a,b,f0,f1 in zip(t,t[1:],f,f[1:])]
        if not all(math.isfinite(value) for value in density):
            return None
    except (ValueError,ArithmeticError):
        return None

    f_text = '、'.join(format(value,'.10g') for value in f)
    e_text = '、'.join(format(value,'.10g') for value in density)
    return (f'以题设阶跃平台计，F=(c−{c[0]:.10g})/({c[-1]:.10g}−{c[0]:.10g})。节点 F 分别为 {f_text}。\n'
            f'各相邻时间区间按 E=ΔF/Δt，依次为 {e_text} {unit}⁻¹。\n'
            f'平均停留时间 = {moments["mean"]:.10g} {unit}\n'
            f'方差 = {moments["variance"]:.10g} {unit}²\n'
            '用同一平台归一，F 无量纲。以区间质量 ΔF 核对 ∫E dt=1。')


def nominal_time(q, unit):
    """Return the stated space time or compute V/q in the table's time unit."""
    expression = r'('+NUMBER+r'(?:\s*/\s*'+NUMBER+r')?)'
    explicit = re.findall(r'(?:名义)?空时\s*(?:为|=|:)\s*'+expression+r'\s*'+TIME,q)
    if explicit:
        if len(explicit)!=1:
            return None
        value,stated = explicit[0]
        return calculate(value)*TIME_IN_SECONDS[stated]/TIME_IN_SECONDS[unit]
    volumes = re.findall(r'有效(?:容积|体积)\s*(?:为|=|:)?\s*('+NUMBER+r')\s*m\^?3(?!\s*/)',q)
    flows = re.findall(r'(?:恒定液量|恒(?:定)?(?:体积)?流量|入口体积流量|(?:^|[,;。])\s*流量)\s*(?:为|=|:)?\s*('
                       +NUMBER+r')\s*m\^?3\s*/\s*'+TIME,q)
    if len(volumes)==len(flows)==1:
        flow,stated=flows[0]
        return number(volumes[0])/number(flow)*TIME_IN_SECONDS[stated]/TIME_IN_SECONDS[unit]
    return None


def pulse_laplace(t,c,k):
    """Integral of c(t) exp(-k t) for linear interpolants."""
    pieces=[]
    for a,b,left,right in zip(t,t[1:],c,c[1:]):
        width=b-a
        z=k*width
        average=-math.expm1(-z)/z if z else 1
        if z<.01:
            first=math.fsum((-z)**i/(math.factorial(i)*(i+2)) for i in range(8))
        else:
            first=(average-math.exp(-z))/z
        pieces.append(width*math.exp(-k*a)*(left*(average-first)+right*first))
    return math.fsum(pieces)


def pulse_second_order_integral(times, readings, kc0):
    """Integral of interpolated c(t) divided by 1+k*C0*t."""
    pieces = []
    for t0, t1, c0, c1 in zip(times, times[1:], readings, readings[1:]):
        width = t1 - t0
        base = 1 + kc0*t0
        z = (kc0*width)/base
        average = math.log1p(z)/z if z else 1
        if z < .01:
            linear = math.fsum((-z)**i/(i+2) for i in range(10))
        else:
            linear = (1-average)/z
        pieces.append((width/base)*(c0*(average-linear)+c1*linear))
    return math.fsum(pieces)


def equal_feed_pulse_evidence(question):
    """Use pulse RTD and equimolar batch kinetics for segregation and ideal limits."""
    q = normalized_units(question).lower()
    if not ('脉冲' in q and '示踪' in q and '不可逆' in q
            and re.search(r'恒(?:定)?(?:体积)?流量|流量恒定',q)
            and re.search(r'线性插值|分段线性|节点间线性|连成线段',q)
            and re.search(r'凝集|离析|隔离流',q)
            and re.search(r'(?<!非)(?:等温|恒温)',q)):
        return None
    if re.search(r'非恒|变流量|非等温|有吸附|示踪剂损失|漏尾|截尾|背景浓度|温度变化|自催化|副反应|梯形|单次梯形',q):
        return None
    mechanism = re.findall(r'(?<![a-z0-9_+])a\s*\+\s*b\s*(?:→|->)\s*([dpr])(?![a-z0-9_+]|\s*\+)',q)
    if len(mechanism)!=1 or not re.search(r'k\s*[×·*]?\s*c_?a\s*[×·*]?\s*c_?b\b',q):
        return None
    unit_c = r'(?:kmol|mmol|mol)\s*/\s*(?:m\^?3|l)'
    value = r'('+NUMBER+r')\s*'
    feed = re.findall(r'\bc_?a_?0\s*=\s*c_?b_?0\s*=\s*'+value+'('+unit_c+')',q)
    k_list = re.findall(r'\bk\s*=\s*'+value+r'((?:m\^?3|l)\s*/\s*\((?:mol|mmol|kmol)\s*[·⋅*]\s*(?:s|min|h)\))',q)
    zero_product = re.findall(r'\bc_?'+mechanism[0]+r'_?0\s*=\s*'+value,q)
    if len(feed)!=1 or len(k_list)!=1 or len(zero_product)!=1:
        return None
    try:
        if number(zero_product[0])!=0:
            return None
        columns = tracer_columns(q)
        if columns is None:
            return None
        unit, t, c = columns
        moments = tracer('脉冲', encode_tracer(t,c,'c')).values
        area, mean = moments['area'], moments['mean']
        tau = nominal_time(q,unit)
        if tau is None or tau<=0:
            return None
        c0, concentration_unit = feed[0]
        k, k_unit = k_list[0]
        initial = number(c0)
        kc0 = number(k)*unit_basis(k_unit)[1]*initial*unit_basis(concentration_unit)[1]*TIME_IN_SECONDS[unit]
        if initial<=0 or kc0<=0:
            return None
        remaining = pulse_second_order_integral(t,c,kc0)/area
        da = kc0*tau
        if not (0<=remaining<=1 and da>0 and math.isfinite(da)):
            return None
        out = initial*remaining
        x_pfr = da/(1+da)
        y_cstr = 1/(.5+math.sqrt(.25+da))
        x_cstr = da*y_cstr*y_cstr
    except (ValueError, ArithmeticError):
        return None
    product = mechanism[0].upper()
    displayed_unit = re.sub(r'\s|\^','',concentration_unit).replace('m3','m³').replace('/l','/L')
    return (f'恒流量，按节点间的线性浓度积分。A=∫c dt={area:.10g}（示踪浓度单位乘 {unit}），'
            f'E(t)=c/A，平均停留时间={mean:.10g} {unit}。'
            f'入口 A、B 等摩尔且计量为 1∶1，每个凝集流体元 C_A=C_B，−dC_A/dt=k C_A²。'
            f'C_A/C_A0=1/(1+kC_A0t)，kC_A0={kc0:.10g} {unit}⁻¹。'
            '用 E 加权平均，分段积分线性示踪浓度 c 除以 1+kC_A0t，可用对数原函数。'
            f'剩余分率 Y={remaining:.10g}，X=1−Y={1-remaining:.10g}，'
            f'C_A=C_B={out:.10g} {displayed_unit}，C_{product}={initial*(1-remaining):.10g} {displayed_unit}。'
            f'理想模型用名义 τ=V/Q={tau:.10g} {unit}，Da=kC_A0τ。'
            f'平推 X=Da/(1+Da)={x_pfr:.10g}。全混取 X=Da(1−X)² 中 0≤X≤1 的根，X={x_cstr:.10g}。')


def ideal_rtd_tail_evidence(question):
    """Work with the dimensionless RTD on its full support, including a point mass."""
    q = normalize_numeric_text(question)
    if not (re.search(r'理想(?:平推|\s*pfr)',q) and re.search(r'理想(?:全混|\s*cstr)',q)
            and re.search(r'θ\s*=\s*t\s*/\s*(?:t[̄¯]|\\bar)',q)
            and all(word in q for word in ('右连续','最终流出','证明'))
            and re.search(r'(?:平均停留时间|均值)[^。;]{0,10}有限',q)
            and re.search(r'零时无|无瞬时流出',q) and re.search(r'1\s*-\s*f\s*\(θ\)',q)):
        return None
    if re.search(r'非理想|串联|并联|旁路|折流|无限均值|失去示踪|出料反应',q):
        return None
    try:
        points = dict.fromkeys((item[1].upper(),number(item[2])) for item in
                               re.finditer(r'\b([fe])\s*\(\s*('+NUMBER+r')\s*\)',q))
    except ValueError:
        return None
    if not points:
        return None
    values = []
    for label, theta in points:
        if label=='F':
            pfr = str(int(theta>=1))
            cstr = -math.expm1(-theta) if theta>0 else 0
        else:
            pfr = '单位冲激（面积为 1）' if theta==1 else '0'
            cstr = math.exp(-theta) if theta>=0 else 0
        values.append(f'{label}({theta:.10g})：平推 {pfr}，全混 {cstr:.10g}')
    return ('对比时间 θ=t/t̄，用 E_θ=dF/dθ。所有模型在 θ<0 时分布为零。'
            '理想平推 F(θ)=0（θ<1）、1（θ≥1），E_θ=δ(θ−1)，在 θ=1 以单位原子解释。'
            '理想全混 F(θ)=1−exp(−θ)，E_θ=exp(−θ)（θ≥0）。'
            + '；'.join(values) + '。'
            '一般反应器 F(0)=0，F(∞)=1，因此充分大的 θ 有 F(θ)≥1/2，∫₀∞F(θ)dθ 发散。'
            '按有限正均值 t̄ 归一，∫₀∞θ dF(θ)=E[θ]=1。'
            '用恒等式 θ=∫₀∞1{u<θ}du，非负被积函数可交换积分次序。'
            '所以 E[θ]=∫₀∞P(θ>u)du=∫₀∞[1−F(u)]du=1。')


def pulse_tracer_evidence(question):
    """Check RTD normalization, moments and first-order model conversions from the input table."""
    q=unicodedata.normalize('NFKC',question).lower().replace('−','-')
    if not ('脉冲' in q and '示踪' in q
            and re.search(r'恒(?:定)?(?:体积)?流量|恒定液量|流量恒定|等流量',q)
            and re.search(r'线性插值|分段线性|连成线段',q)):
        return None
    if re.search(r'非恒|变流量|流量(?:随|变化|不恒定)|有吸附|示踪剂损失|漏尾|截尾|'
                 r'梯形|右端点|左端点|阶跃|多条(?:响应|曲线)|多次(?:注入|脉冲)',q):
        return None
    try:
        columns=tracer_columns(q)
        if not columns:
            return None
        unit,t,c=columns
        moments=tracer('脉冲',encode_tracer(t,c,'c')).values
        area,mean,var=(moments[key] for key in ('area','mean','variance'))
        tau=nominal_time(q,unit)
        if tau is not None and (not math.isfinite(tau) or tau<=0):
            return None
        result=(f'按题设分段线性计算 A=∫c dt={area:.10g}（浓度单位乘 {unit}），'
                f'平均停留时间 {mean:.10g} {unit}，方差 {var:.10g} {unit}²。'
                '写 E(t)=c(t)/A，F(t)=∫₀ᵗE(u)du，检查 F(∞)=1。')
        if tau is not None:
            result+=(f'名义空时 τ=V/Q={tau:.10g} {unit}，独立于示踪浓度面积。θ=t/τ，Eθ(θ)=τE(τθ)，Fθ(θ)=F(τθ)。'
                     f'对比均值 {mean/tau:.10g}，对比方差 {var/tau**2:.10g}。')

        reaction=re.findall(r'(?<![a-z0-9_])k\s*=\s*('+NUMBER+r')\s*'+TIME+r'\s*\^?\s*-1(?!\d)',q)
        first_order='一级' in q and '不可逆' in q and not re.search(r'非一级|非不可逆|温度(?:改变|变化)|多重反应',q)
        if first_order and len(reaction)==1 and re.search(r'凝集流|隔离流|多釜串联|转化率',q):
            value,rate_unit=reaction[0]
            k=number(value)*TIME_IN_SECONDS[unit]/TIME_IN_SECONDS[rate_unit]
            if k<0:
                return result
            remaining=pulse_laplace(t,c,k)/area
            if not 0<=remaining<=1+1e-12:
                return result
            result+=(f'一级凝集流 X=1−∫E(t)exp(−kt)dt={1-min(1,remaining):.10g}，'
                     '在每区间用线性 c(t) 乘指数后积分。')
            if re.search(r'多釜|多级混合',q) and var>0:
                n=mean**2/var
                if n>=1:
                    series=-math.expm1(-n*math.log1p(k*mean/n))
                    result+=(f'由均值和方差拟合等效釜数 N=均值²/方差={n:.10g}，'
                             f'X=1−(1+k·均值/N)^(-N)={series:.10g}。')
            if tau is not None:
                da=k*tau
                result+=(f'理想平推 X=1−exp(−kτ)={-math.expm1(-da):.10g}，'
                         f'理想全混 X=kτ/(1+kτ)={da/(1+da):.10g}。')
        return result
    except (ValueError,ArithmeticError):
        return None


def tracer_proof(q):
    if ('脉冲' not in q or '示踪' not in q or '方差' not in q
            or re.search(r'不等流量|非等流量|非恒流|流量随|有吸附|示踪剂损失|交换流|化学反应|加上|再加|另加|偏置|常数项|零漂|分别注入|各注入|不同脉冲',q)):
        return None
    if re.search(r'等流量|恒流量|恒定流量',q) and re.search(
            r'(?:所有|全体|全部)(?:测得的)?\s*c\(t\)\s*(?:同时|统一|一起)?乘(?:以)?\s*('+NUMBER+r')(?=\s*[,。;])',q):
        scale=re.search(r'乘(?:以)?\s*('+NUMBER+r')',q)
        if number(scale[1])<=0 or not re.search(r'均值|平均停留时间',q):
            return None
        return ('等流量脉冲并扣除基线。若 C′(t)=aC(t)，a>0，令 I=∫C(t)dt，则 I′=aI。'
                '因此 E′(t)=aC(t)/(aI)=E(t)，μ′=∫tE′dt=μ，σ′²=∫(t−μ)²E′dt=σ²。'
                '平均停留时间与方差均不变。若漏测尾部，以上等式只适用于已测区间的归一化结果；'
                '统一放大不能恢复缺失的尾部面积和矩。依据 [R-RTD]。')
    if not ('等流量' in q and re.search(r'两条|两股',q) and '支路' in q and re.search(r'汇合|混合',q)
            and '守恒' in q and re.search(r'同一|相同',q)):
        return None
    pattern=r'\s*('+NUMBER+r')\s*(?:和|与|、)\s*('+NUMBER+r')\s*'
    shared=re.search(r'均值(?:均为|都是|相同均为)\s*('+NUMBER+r')\s*min(?![a-z0-9])',q)
    distinct=re.search(r'均值分别为'+pattern+r'min(?![a-z0-9])',q)
    variances=re.search(r'方差分别为'+pattern+r'min\^?2(?![a-z0-9])',q)
    if bool(shared)==bool(distinct) or not variances:
        return None
    means=(shared[1],shared[1]) if shared else distinct.groups()
    return blend_moments(dict(q='1,1',mean=','.join(means),var=','.join(variances.groups()))).report()+'\n本题均值用 min，方差用 min²。'


def half_life_proof(q):
    if not (all(w in q for w in ('等温','恒容','间歇','半衰期'))
            and not re.search(r'非等温|变容|(?<!不)可逆|进料|加料|支路|副反应|改变温度',q)
            and re.search(r'第二次与第一次|第二次对第一次|后者与前者',q)):
        return None
    exponent=r'([+-]?(?:\d+(?:\.\d+)?|\.\d+)(?:/\d+)?)'
    law=re.search(r'-\s*dc(?:_?a)?/dt\s*=\s*k\s*[*·]?\s*c(?:_?a)?\s*\^\s*(?:\('+exponent+r'\)|'+exponent+r')\s*[,;。]',q)
    initial=re.search(r'初始浓度分别为\s*c\s*(?:和|与|、)\s*('+NUMBER+r')\s*[*·]?\s*c\s*[。;,]',q)
    if not law or not initial or not re.search(r'k\s*>\s*0|正速率常数',q):
        return None
    parts=(law[1] or law[2]).split('/')
    denominator=number(parts[1]) if len(parts)==2 else 1
    require(denominator!=0,'级数的分母须非零。')
    n=number(parts[0])/denominator
    factor=number(initial[1])
    require(factor>0,'两次初始浓度必须为正。')
    first=(math.log(2) if n==1 else math.expm1((n-1)*math.log(2))/(n-1))
    ratio=factor**(1-n)
    return (f'令初始浓度为 C₀，积分 t₁/₂=∫从 C₀/2 到 C₀ dC/(kC^n)。'
            +('n=1 时 t₁/₂=ln(2)/k。' if n==1 else 'n≠1 时 t₁/₂=[2^(n−1)−1] C₀^(1−n)/[(n−1)k]。')
            +f' 本题 n={n:g}，两次半衰期分别为 {first:.9g}·c^({1-n:g})/k 和 '
            f'{first:.9g}·({factor:g}c)^({1-n:g})/k。第二次除以第一次得到 {factor:g}^(1−n)，ratio = {ratio:.9g}。\n'
            '从速率量纲得 [k]=[浓度]^(1−n)/[时间]，故 C₀^(1−n)/k 的量纲为时间。依据 [061]。')


def net_product_proof(q):
    if not (all(term in q for term in ('等温','恒容','间歇','不可逆','一级','累计选择性'))
            and re.search(r'初始(?:只有|仅含|只含)\s*a(?![a-z])',q)
            and re.search(r'已(?:经)?(?:消耗|耗)\s*a',q)
            and not re.search(r'非等温|变容|支路|并联|加入|进料|副反应',q)):
        return None
    scheme=re.search(r'(?<![a-z0-9+])a\s*(?:→|->)\s*([a-z])\s*(?:→|->)\s*([a-z])(?![a-z0-9+])',q)
    if not scheme or len({'a',*scheme.groups()})!=3 or len(re.findall(r'→|->',q))!=2:
        return None
    mid=scheme[1]
    if not re.search(mid+r'\s*(?:的)?净生成速率(?:为负|是负|小于\s*(?:零|0))',q):
        return None
    s=mid.upper()
    return (f'由 dC_{s}/dt=k₁C_A−k₂C_{s}，净速率为负只说明 {s} 越过浓度峰后正在减少。'
            f'由积分因子得到 C_{s}(t)=∫₀ᵗ k₁C_A(u)exp[−k₂(t−u)]du，对正速率常数和有限 t>0 严格为正。'
            f'此时 C_A₀−C_A>0，故按已耗 A 计的累计选择性为正，Φ=C_{s}/(C_A₀−C_A)。'
            f'在浓度峰值处 dC_{s}/dt=0，同样有 Φ>0。依据 [R-SERIES]。')
