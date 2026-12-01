"""Deterministic methods for photographed textbook exercise families."""
import math
import re

from 数值工具 import NUMBER, TIME, TIME_IN_SECONDS, line_fit, normalize_numeric_text
from 确定性求解 import tracer
from 进阶校核 import integrate_refined
from 示踪与动力学推导 import encode_tracer, pulse_laplace

VALUE = r'\s*(?:为|=|:)?\s*('+NUMBER+r')'
LENGTHS = {'m': 1.0, 'cm': 1e-2, 'mm': 1e-3}
SECONDS = {'s': 's', '秒': 's', 'min': 'min', '分钟': 'min', 'h': 'h', '小时': 'h'}


def columns(q, *labels):
    table = []
    for label in labels:
        found = list(re.finditer(
            rf'^\s*\|?\s*(?:{label})\s*(?:[=:]|\|)\s*'
            rf'(?P<readings>{NUMBER}(?:[ \t]*[,、|][ \t]*{NUMBER})+)\s*\|?\s*$', q, re.M))
        if len(found) != 1:
            return None
        table.append([float(value) for value in re.split(r'[,、|]', found[0]['readings'])])
    if len({len(row) for row in table}) != 1 or not all(
            math.isfinite(value) for row in table for value in row):
        return None
    return table


def first_order_reactor_comparison(q):
    if not (all(word in q for word in ('间歇', '空时', '空速'))
            and re.search(r'等温|恒温', q) and re.search(r'液相|恒密度', q)
            and re.search(r'一级|一阶', q) and re.search(r'平推流|\bpfr\b', q)
            and re.search(r'全混流|全混釜|\bcstr\b', q)):
        return None
    if re.search(r'非等温|非恒|非一级|(?<!不)可逆|回流|循环|串联|副反应|加料|变体积|体积变化|'
                 r'膨胀|不同温度|活化能|反应器(?:大小|体积|容积)', q):
        return None
    time_data = re.findall(rf'(?<![a-z0-9.])({NUMBER})\s*{TIME}(?=\.?\s*(?:后|[，,。;；]|$))', q)
    percents = re.findall(rf'(?:转化(?:掉|率)?|\bx_?a?\b){VALUE}\s*%', q)
    if len(time_data) != 1 or len(percents) != 1 or len(re.findall(NUMBER, q)) != 2:
        return None
    t, unit = time_data[0]
    elapsed, x = float(t), float(percents[0])/100
    if not (0 < elapsed < math.inf and 0 < x < 1):
        return None
    unit = SECONDS[unit]
    k = -math.log1p(-x)/elapsed
    tau_mix = x/(k*(1-x))
    return ('等温恒密度液相，按同一进料体积流量定义空时 τ=V/Q₀，空速 SV=Q₀/V=1/τ。\n'
            f'间歇 t=−ln(1−X)/k，代入 X={x:g} 得 k={k:.9g} {unit}⁻¹。\n'
            f'平推流 τ_PFR=∫₀ˣ dX/[k(1−X)]={elapsed:.9g} {unit}，'
            f'SV_PFR={1/elapsed:.9g} {unit}⁻¹。\n'
            f'全混釜取出口速率，τ_CSTR=X/[k(1−X)]={tau_mix:.9g} {unit}，'
            f'SV_CSTR={1/tau_mix:.9g} {unit}⁻¹。'
            '回代 X=kτ_CSTR/(1+kτ_CSTR) 得原转化率。'
            '\n[R-FLOW] 反应工程3.1.pdf 理想反应器物料衡算')


def closed_tank_count(q):
    if not (re.search(r'封闭|两端闭式|闭式边界|闭式.闭式', q)
            and '串联' in q and re.search(r'釜[的]?(?:数目|数量|数)|几[个级]釜|几级', q)):
        return None
    if re.search(r'开式|开口|非封闭|非等容|不等容|同时求|另求|转化率|给定方差|绘图', q):
        return None
    matched = re.findall(rf'\b[ed]_?(?:z|ax)\s*/\s*\(?\s*u\s*l\s*\)?{VALUE}', q)
    pe_field = re.findall(rf'\bpe{VALUE}', q)
    if len(matched)+len(pe_field) != 1 or len(re.findall(NUMBER, q)) != 1:
        return None
    stated = float((matched or pe_field)[0])
    if not 0 < stated < math.inf:
        return None
    pe = 1/stated if matched else stated
    if pe < .03:
        variance = math.fsum(2*(-pe)**i/math.factorial(i+2) for i in range(7))
    else:
        variance = (2/pe)*(1+math.expm1(-pe)/pe)
    equivalent = 1/variance
    return ('按两端闭式轴向扩散模型，令 Pe=uL/E_z。'
            f'Pe={pe:.9g}，对比方差 σ_θ²=(2/Pe)[1−(1−e^(−Pe))/Pe]={variance:.9g}。\n'
            f'等容串联全混釜有 σ_θ²=1/N，矩匹配得 N={equivalent:.9g}；'
            f'整数近似取 {round(equivalent)} 个釜，近似方差为 {1/round(equivalent):.9g}。'
            '闭式边界下不能直接用大 Pe 极限 σ_θ²≈2/Pe。'
            '\n[R-BOUNDARY] 反应工程4.2.pdf 轴向扩散模型')


def segmented_dispersion(q):
    if not (all(word in q for word in ('颗粒', '空隙率', '方差'))
            and re.search(r'空隙率(?:保持)?(?:均)?相同|相同(?:的)?(?:床层)?空隙率', q)
            and re.search(r'出口|管末|最后', q)):
        return None
    if re.search(r'流速变化|变流量|不同流速|非等密度|反应转化|严重返混|闭式精确解|温度变化', q):
        return None
    lengths = re.findall(rf'(?:一根\s*|总(?:长度|长)\s*(?:为|=|:)?\s*)({NUMBER})\s*(mm|cm|m)(?:长|[;,。\s]|$)', q)
    durations = re.findall(rf'(?:通过[所的]{{0,2}}时间|总停留时间){VALUE}\s*{TIME}', q)
    coeffs = re.findall(rf'\b[ed]_?(?:z|ax)\s*/\s*\(?\s*u\s*d_?p\s*\)?{VALUE}', q)
    pairs = re.findall(rf'({NUMBER})\s*(mm|cm|m)\s*(?:长\s*)?充填(?:有)?\s*({NUMBER})\s*(mm|cm|m)', q)
    if not (len(lengths) == len(durations) == len(coeffs) == 1 and len(pairs) >= 2):
        return None
    total = float(lengths[0][0])*LENGTHS[lengths[0][1]]
    elapsed = float(durations[0][0])*TIME_IN_SECONDS[durations[0][1]]
    coeff = float(coeffs[0])
    layers = [(float(length)*LENGTHS[unit], float(size)*LENGTHS[diam_unit])
              for length, unit, size, diam_unit in pairs]
    values = [total, elapsed, coeff, *(x for pair in layers for x in pair)]
    if (not all(math.isfinite(value) and value > 0 for value in values)
            or not math.isclose(math.fsum(length for length, _ in layers), total, rel_tol=1e-8)):
        return None
    u = total/elapsed
    if min(length/(coeff*dp) for length, dp in layers) < 12:
        return None
    contributions = [2*coeff*dp*length/u**2 for length, dp in layers]
    var = math.fsum(contributions)
    if not math.isfinite(var):
        return None
    body = ' + '.join(f'{value:.9g}' for value in contributions)
    return (f'同空隙率、同管径、体积流量近似不变，孔隙流速 u=L/t={u:.9g} m/s。'
            f'各段 E_z={coeff:g}u d_p，各段均满足大 Pe 的小扩散近似。\n'
            '理想入口脉冲下，各段方差近似相加。单段 σ_i²≈2E_zi L_i/u³。'
            f'故出口方差 σ_t²≈{body}={var:.9g} s²。\n'
            f'若用 θ=t/平均时间，无量纲方差 σ_θ²≈{var/elapsed**2:.9g}。'
            '\n[R-ALBUM-SECTIONPULSE] 反应工程4.2.pdf 与分段轴向扩散衡算')


def pulse_same_mean(q):
    if not (all(word in q for word in ('示踪', '全混', '转化率'))
            and re.search(r'某一级反应|一级反应|一阶反应|不可逆一级|不可逆一阶', q)
            and re.search(r'δ\s*函数|脉冲|delta\s*函数', q)
            and re.search(r'(?:同样|同一|相同)(?:的)?\s*(?:τ|平均停留时间|空时)', q)):
        return None
    if re.search(r'非一级|非等温|温度变化|(?<!不)可逆|随时间变化|变流量|回流|不完全|截尾|多釜|方差|'
                 r'平推流转化率|求.{0,6}(?:速率常数|平均停留时间)', q):
        return None
    times = re.findall(r'^\s*\|?\s*t\s*/\s*'+TIME+r'(?=\s*[=:|])', q, re.M)
    series = columns(q, r't\s*/\s*'+TIME, r'c\s*\(\s*t\s*\)|出口示踪浓度')
    conversions = re.findall(rf'(?:转化率\s*(?:x_?[a-z]+)?|x_?af){VALUE}\s*(%?)', q)
    if len(times) != 1 or series is None or len(conversions) != 1:
        return None
    t, c = series
    if (len(t) < 3 or t[0] < 0 or any(b <= a for a,b in zip(t,t[1:]))
            or c[0] != 0 or c[-1] != 0 or min(c) < 0 or not any(c)):
        return None
    value, percentage = conversions[0]
    xref = float(value)/(100 if percentage else 1)
    if not 0 < xref < 1:
        return None
    moments = tracer('脉冲', encode_tracer(t, c, 'c')).values
    area, mean = moments['area'], moments['mean']
    da = xref/(1-xref)
    k = da/mean
    remaining = pulse_laplace(t,c,k)/area
    xt = 1-remaining
    if not 0 <= xt <= 1:
        return None
    unit = SECONDS[times[0]]
    return ('将表内相邻点作线性插值，首尾为零，按恒定出口流量且表外无显著示踪信号计。\n'
            f'∫c dt={area:.9g}，τ=∫t c(t)dt/∫c(t)dt={mean:.9g} {unit}。'
            f'同一平均停留时间的理想全混釜给 kτ=X_f/(1−X_f)={da:.9g}，'
            f'k={k:.9g} {unit}⁻¹。\n'
            '一级反应余量是 exp(−kt) 与 E(t)=c(t)/∫c dt 的加权平均。'
            f'逐段积分得出口余量 {remaining:.9g}，故本反应器 X_A={xt:.9g}（{xt:.6%}）。'
            '用 0≤exp(−kt)≤1 检查余量，且归一化面积为 1。'
            '\n[R-ALBUM-PULSERATE] 反应工程4.1.pdf 示踪分布与一级反应')


def surface_fugacity_fit(q):
    if not ('逸度' in q and re.search(r'求[^。\n]*(?:常数|\bk_?a\b)', q)
            and re.search(r'k\s*\*?\s*k_?a\s*\*?\s*f\s*/\s*\(\s*1\s*\+\s*k_?a\s*\*?\s*f\s*\)\^?2', q)):
        return None
    if re.search(r'还求|另求|变温|外膜|误差棒|置信区间|强制过原点|非线性回归|加权回归', q):
        return None
    series = columns(q, r'p\s*/\s*atm', r'f\s*/\s*p', r'r_?0')
    if series is None or min(map(min, series)) <= 0 or len(series[0]) < 3:
        return None
    pressure, ratio, rates = series
    f = [p*s for p, s in zip(pressure, ratio)]
    y = [math.sqrt(a/r) for a,r in zip(f,rates)]
    m, b, r2 = line_fit(f,y)
    if min(m,b) <= 0 or r2 is None:
        return None
    k, ka = 1/(m*b), m/b
    prediction = [k*ka*a/(1+ka*a)**2 for a in f]
    i = max(range(len(rates)), key=lambda index: abs(prediction[index]/rates[index]-1))
    return ('由 f=p(f/p) 求逸度，f 的单位为 atm。将 r₀=kK_A f/(1+K_A f)² 线性化为 '
            'y=√(f/r₀)=b+mf，b=1/√(kK_A)，m=K_A/√(kK_A)。\n'
            f'用全部 {len(f)} 个点作 Excel 散点图，横轴 f、纵轴 y，添加含截距线性趋势线。'
            f'斜率 m={m:.9g}，截距 b={b:.9g}，R²={r2:.9g}。\n'
            f'K_A=m/b={ka:.9g} atm⁻¹；k=1/(mb)={k:.9g} mol/(h·g催化剂)。'
            f'回代检查，逸度 {f[i]:.9g} atm 处，预测速率 {prediction[i]:.9g}、实测速率 {rates[i]:.9g}。'
            '两值的偏差需要保留，拟合近似适用于实验工况。'
            '\n[R-ALBUM-FUGACITY] 反应工程6.1.pdf 表面反应控速与初速拟合')


def mixed_absorption_balance(q):
    if not (re.search(r'气液(?:分)?界面|气液分界面', q) and re.search(r'两相均|均处于', q)
            and '全混流' in q and '快速反应' in q and re.search(r'a\s*(?:\([^)]*\))?\s*\+\s*b\s*(?:\([^)]*\))?\s*(?:→|->)', q)
            and '吸收速率' in q and '反应速率' in q and re.search(r'出口[^。]*浓度', q)):
        return None
    if re.search(r'变压|变温|非理想|气相惰性[^。]*吸收|产物挥发|液相体积变化|反应可逆|'
                 r'气相产物|非稳态|另求|求塔高|\bc_?a\s*=|\bv_?l\s*=', q):
        return None
    patterns = (r'(?<![a-z\d_])p_?a_?0'+VALUE+r'\s*atm',
                r'(?<![a-z\d_])v_?g_?0'+VALUE+r'\s*cm\^?3/min',
                r'(?<![a-z\d_])v_?g(?!_?0)'+VALUE+r'\s*cm\^?3/min',
                r'(?<![a-z\d_])c_?b_?0'+VALUE+r'\s*mol/l',
                r'(?<![a-z\d_])v_?l_?0'+VALUE+r'\s*cm\^?3/min',
                r'气液分?界面(?:面)?积'+VALUE+r'\s*cm\^?2',
                r'(?<![\d.])('+NUMBER+r')\s*°c\s*[,、]\s*('+NUMBER+r')\s*atm')
    matches = [re.findall(p,q) for p in patterns]
    if not all(len(group) == 1 for group in matches):
        return None
    pa, vin, vout, cb, vl, area = [float(row[0]) for row in matches[:-1]]
    temp, pressure = (float(value) for value in matches[-1][0])
    temp += 273.15
    if (not all(math.isfinite(value) for value in (pa,vin,vout,cb,vl,area,temp,pressure))
            or not (temp > 0 and pressure > pa > 0 and cb > 0 and vl > 0 and area > 0)
            or not (vin > vout >= vin*(1-pa/pressure))):
        return None
    rt = (8.31446261815324/101.325)*temp
    pa_out = pressure-(pressure-pa)*vin/vout
    captured = pressure*(vin-vout)*1e-3/rt
    flux = captured/area
    cb_out = cb-captured/(vl*1e-3)
    if cb_out <= 0:
        return None
    return ('按稳态、气体同温同压且惰性不吸收，'
            f'(P−p_A0)v_G0=(P−p_A)v_G 给 p_A={pa_out:.9g} atm。'
            f'A 的气相净损失等于 P(v_G0−v_G)/(RT)={captured:.9g} mol/min。\n'
            f'单位界面面积吸收通量 −r′_A={flux:.9g} mol/(cm²·min)'
            f'={flux/60:.9g} mol/(cm²·s)。\n'
            '按快速反应使液相残余 A 可忽略、液体流量近似不变，每摩尔 A 消耗一摩尔 B。'
            f'B 的出口浓度 C_B≈C_B0−ṅ_A,abs/v_L={cb_out:.9g} mol/L。'
            f'总反应速率≈{captured:.9g} mol/min；按液相体积计则为 '
            f'{captured:.9g}/V_L mol/(L·min)，其中 V_L 用 L，题图只给符号。'
            '若液相带走的 A 不可忽略，应从总吸收量减 v_L C_A 后再求反应速率。'
            '\n[R-ALBUM-ABSORPTION] 气液全混流总量与组分衡算')


def constant_flow_adiabatic_beds(q):
    if not (all(word in q for word in ('乙炔', '乙腈', '绝热', '段间', '间接冷却', '催化剂'))
            and re.search(r'(?:每|各)段入口温度[^。]{0,12}相同', q)
            and re.search(r'k\s*\(\s*1\s*-\s*(?:[xz]_?a)\s*\)', q)
            and re.search(r'kmol[^/\n]{0,12}/\s*\(\s*h\s*[·⋅*]\s*kg', q)
            and re.search(r'c2h2\s*\+\s*nh3\s*(?:→|->)\s*ch3cn\s*\+\s*h2', q)
            and re.search(r'求[^。]{0,20}催化剂|需催化剂', q)):
        return None
    if re.search(r'加进冷料|段间补料|循环|副反应|压降|热损失|不同温区|另外|比较|求床层', q):
        return None

    stages = re.findall(r'([2-9二两三四五六七八九])\s*段绝热', q)
    feed = re.findall(rf'摩尔比[^=;。]+[=:]\s*1\s*:\s*({NUMBER})\s*:\s*({NUMBER})', q)
    capacity = re.findall(r'\bc_?p'+VALUE+r'\s*kj\s*/\s*\(\s*kmol\s*[·⋅*]\s*(?:k|°c)\s*\)', q)
    heat = re.findall(r'\+\s*('+NUMBER+r')\s*kj', q)
    outlet = re.findall(r'(?:每|各)段出口温度(?:均)?'+VALUE+r'\s*(°c|k)', q)
    kinetics = re.findall(r'\bk\s*=\s*('+NUMBER+r')\s*\*?\s*exp\(\s*-\s*('+NUMBER+r')\s*/\s*t\s*\)', q)
    conversion = re.findall(r'乙炔转化率(?:达|达到)?'+VALUE+r'\s*%', q)
    production = re.findall(r'日产\s*乙腈'+VALUE+r'\s*(?:t|吨)(?![a-z])', q)
    if any(len(found) != 1 for found in (stages,feed,capacity,heat,outlet,kinetics,conversion,production)):
        return None

    n = int(stages[0].translate(str.maketrans('二两三四五六七八九','223456789')))
    b,h2 = map(float, feed[0])
    cp,q_j = float(capacity[0]), float(heat[0])*1000
    leaving = float(outlet[0][0])+(273.15 if outlet[0][1]=='°c' else 0)
    frequency,activation = map(float, kinetics[0])
    x = float(conversion[0])/100
    mass_kg_per_day = float(production[0])*1000
    if not (0<x<1 and b>=x and 0<=h2<math.inf and all(math.isfinite(value) and value>0
                                     for value in (b,cp,q_j,leaving,frequency,activation,mass_kg_per_day))):
        return None
    slope = q_j/((1+b+h2)*cp)
    delta_x = x/n
    inlet = leaving-slope*delta_x
    if inlet <= 0:
        return None
    flow = mass_kg_per_day/(41.052*24*x)

    weights = []
    for i in range(n):
        base = i*delta_x

        def inverse_rate(z):
            temperature = inlet+slope*z
            return math.exp(activation/temperature)/(frequency*(1-base-z))

        integral,_ = integrate_refined(inverse_rate,0,delta_x)
        weights.append(flow*integral)
    by_bed = '、'.join(f'{weight:.9g}' for weight in weights)
    return ('按给定的单位催化剂质量速率计算，产率按一摩尔乙炔生成一摩尔乙腈。'
            f'F_A0=日报产量/(24×41.052×X)={flow:.9g} kmol/h。\n'
            '反应前后总气相摩尔数不变。段间冷却只改变温度；按题给同一平均热容，'
            f'dT/dX={q_j:.9g}/[(1+{b:g}+{h2:g})×{cp:g}]={slope:.9g} K。'
            f'相同的段入口、段出口温差给每段 ΔX={delta_x:.9g}，入口温度 {inlet:.9g} K。\n'
            '各段取累计转化率 X，上段出口 X 作下段起点。'
            f'在本段 T(X)={inlet:.9g}+{slope:.9g}(X−X_{{i−1}})，'
            '分别积分 W_i=F_A0∫dX/[k(T)(1−X)] 并加密复算。'
            f'各段 W_i 为 {by_bed} kg，总催化剂量 W={math.fsum(weights):.9g} kg。'
            f'回代每段末温度为 {leaving:.9g} K，末段累计 X={x:.9g}。'
            '\n[R-ALBUM-BEDSTAGES] 反应工程9.1.pdf PDF 第19页')


def esterification_batch(q):
    if not (all(word in q for word in ('可逆', '水溶液', '乙酸', '乙醇', '密度', '转化率', '忽略逆反应', '平衡'))
            and re.search(r'酯化|ch3cooc2h5', q)):
        return None
    if re.search(r'变容|变温|非等温|初始[^。]{0,16}(?:有酯|含酯)|非理想|补料|半间歇|蒸发分离|回流', q):
        return None
    patterns = (r'(?<![a-z0-9.])('+NUMBER+r')\s*l\s*水溶液',
                r'(?:含|含有)\s*(?:乙酸|ch3cooh)'+VALUE+r'\s*kg',
                r'(?:含|含有)\s*(?:乙醇|c2h5oh)'+VALUE+r'\s*kg',
                r'密度[^。]{0,30}?'+VALUE+r'\s*kg/m\^?3',
                r'经过'+VALUE+r'\s*min',
                r'\bk_?1'+VALUE+r'\s*\[?\s*l\s*/\s*\(\s*(?:mol[·*⋅]min|min[·*⋅]mol)\s*\)',
                r'\bk_?2'+VALUE+r'\s*\[?\s*l\s*/\s*\(\s*(?:mol[·*⋅]min|min[·*⋅]mol)\s*\)')
    values = [re.findall(pattern,q) for pattern in patterns]
    if any(len(row)!=1 for row in values) or not re.search(r'\d+\s*°c\s*时|恒温|等温',q):
        return None
    volume, mass_a, mass_b, density, duration, kf, kr = [float(row[0]) for row in values]
    if not all(x>0 and math.isfinite(x) for x in (volume,mass_a,mass_b,density,duration,kf,kr)):
        return None
    water = density*volume/1000-mass_a-mass_b
    if water<=0:
        return None
    a = 1000*mass_a/(60.052*volume)
    b = 1000*mass_b/(46.068*volume)
    s = 1000*water/(18.01528*volume)

    def extent(reverse):
        source = kf*a*b
        linear = kf*(a+b)+reverse*s
        # Expanded discriminant avoids cancellation near the equimolar irreversible limit.
        cross = kf*(a+b)*reverse*s
        root = math.sqrt((kf*(a-b))**2+2*cross+(reverse*s)**2+4*reverse*source)
        eq = 2*source/(linear+root)
        if root==0:
            z = a-a/(1+kf*a*duration)
        else:
            growth = -math.expm1(-root*duration)
            z = 2*source*growth/(2*root+(linear-root)*growth)
        return z,eq

    z,eq = extent(kr)
    irreversible,_ = extent(0)
    if not (0<=z<=eq<=min(a,b)*(1+1e-12) and z<=irreversible<=min(a,b)*(1+1e-12)):
        return None
    if not math.isclose(kf*(a-eq)*(b-eq), kr*eq*(s+eq), rel_tol=2e-9):
        return None
    return (f'按等温、液体恒容和初始无酯计，盐酸质量相对很小。水质量为 {water:.9g} kg，'
            f'初始乙酸 a={a:.9g}、乙醇 b={b:.9g}、水 s={s:.9g} mol/L。\n'
            '设 z 为每升反应进度，dz/dt=k₁(a−z)(b−z)−k₂z(s+z)，z(0)=0。'
            '积分 t=∫₀ᶻ dz/[k₁(a−z)(b−z)−k₂z(s+z)]，X=z/a。'
            f'{duration:g} min 的可逆结果 X={z/a:.9g}（{z/a:.6%}）；'
            f'令 k₂=0 在同一时间给 X={irreversible/a:.9g}（{irreversible/a:.6%}）。\n'
            f'平衡取净速率零点 z={eq:.9g} mol/L，X_eq={eq/a:.9g}（{eq/a:.6%}）。'
            '回代正逆速率相等。实验可保持相同温度，观察组分浓度是否随时间达到平台，并核对反应商。'
            '\n[R-ALBUM-ESTER] 反应工程2.1.pdf 可逆间歇动力学')


def photo_exercise_answer(question):
    q = normalize_numeric_text(question)
    # Limit complete-answer routing to single-purpose statements with an explicit model.
    if re.search(r'附加问|补充问|另(?:求|问|算)|还(?:求|问|算)|画出|推导通式|结合另图|\[看不清\]|［看不清］', q):
        return None
    methods = (first_order_reactor_comparison, closed_tank_count, segmented_dispersion,
               pulse_same_mean, surface_fugacity_fit, mixed_absorption_balance,
               constant_flow_adiabatic_beds, esterification_batch)
    for solve in methods:
        try:
            result = solve(q)
        except (ValueError, ArithmeticError):
            continue
        if result:
            return '本机独立推导\n'+result
    return None
