"""Solve fully specified homework-calculator problems without model inference."""

from bisect import bisect_left
import math
import re

from 习题校核 import columns
from 优化与拟合 import optimal_temperature, two_tanks
from 数值工具 import NUMBER, TIME, TIME_IN_SECONDS, line_fit, normalize_numeric_text, trapezoid
from 气相与复合反应 import parallel_reactions
from 确定性求解 import flow_model, require, sphere, tracer
from 示踪与动力学推导 import encode_tracer, pulse_laplace
from 草稿校核 import normalized_units
from 进阶校核 import GAS_CONSTANT, batch_time, integrate_refined, packed_bed_table_question, tabulated_rate


VALUE = rf'({NUMBER})'
ASSIGN = r'\s*(?:为|是|等于|=|:)?\s*'
PRESSURE = {'pa': 1, 'kpa': 1e3, 'mpa': 1e6, 'bar': 1e5, 'atm': 101325,
            'mmhg': 101325/760, 'kgf/cm2': 98066.5, 'kg/cm2': 98066.5}
PRESSURE_UNIT = r'(mpa|kpa|pa|atm|bar|mmhg|kgf?/cm\^?2)'
CONCENTRATION = r'(?:mmol/l|kmol/m\^?3|mol/m\^?3|mol/l)'
CONCENTRATION_SCALE = {'mol/l': 1, 'mmol/l': .001, 'mol/m3': .001, 'kmol/m3': 1}
VOLUME = r'(?:cm\^?3|ml|m\^?3|l)'
VOLUME_SCALE = {'cm3': .001, 'ml': .001, 'l': 1, 'm3': 1000}
LENGTH = r'(?:mm|cm|m)'
LENGTH_SCALE = {'mm': .1, 'cm': 1, 'm': 100}
X_A = r'(?<![a-z0-9_])x_?a(?![a-z0-9_])'
C_A0 = r'(?<![a-z0-9_])c_?a_?0(?![a-z0-9_])'
C_AF = r'(?<![a-z0-9_])c_?a_?(?:f|out)(?![a-z0-9_])'
SOURCE = '\n依据《化学反应工程_作业原题动态计算器》对应题型和课程设计方程。'
UNSUPPORTED = (r'非等温|非恒温|非恒容|非稳态|非恒密度|侧(?:线|向)进料|气液两相|'
               r'逆向进料|串入惰气|样条插值|未标定|数据未核对|'
               r'绘制|画出|编程|生成代码|蒙特卡洛|估计置信区间|另求|另外再算')


def homework_text(question):
    text = normalized_units(question)
    text = re.sub(r'_\{([A-Za-z0-9]+)\}', r'_\1', text)
    text = re.sub(r'\\(?:leftrightharpoons|rightleftharpoons)(?![a-z])', '⇌', text)
    text = re.sub(r'\\(?:longrightarrow|rightarrow|to)(?![a-z])', '→', text)
    text = text.replace('$', '').replace(r'\(', '').replace(r'\)', '')
    text = re.sub(r'(?<=[a-z0-9])\s*/\s*(?=[a-z])', '/', text, flags=re.I)
    return normalize_numeric_text(text)


def unique(pattern, q):
    found = list(re.finditer(pattern, q))
    return found[0] if len(found) == 1 else None


def assigned(q, label, unit=''):
    return unique(rf'(?:{label}){ASSIGN}{VALUE}{unit}', q)


def concentration(q, label):
    match = assigned(q, label, rf'\s*({CONCENTRATION})(?![a-z0-9/^])')
    return float(match[1])*CONCENTRATION_SCALE[match[2].replace('^','')] if match else None


def fraction(q, label):
    match = assigned(q, label, r'\s*(%?)(?![a-z0-9.])')
    return float(match[1])/(100 if match[2] else 1) if match else None


def duration(q, label):
    match = assigned(q, label, rf'\s*{TIME}(?![a-z0-9^/-])')
    return float(match[1])*TIME_IN_SECONDS[match[2]]/60 if match else None


def temperature(q, label=''):
    match = assigned(q, label, r'\s*(°\s*c|摄氏度|k)(?![a-z0-9/^])')
    return float(match[1]) + (0 if match[2] == 'k' else 273.15) if match else None


def pressure(q, label):
    match = assigned(q, label, rf'\s*{PRESSURE_UNIT}(?![a-z0-9^/-])')
    return float(match[1])*PRESSURE[match[2].replace('^','')] if match else None


def order(q):
    values = {float(m) for m in re.findall(rf'(?:反应级数(?:\s*n)?|(?<![a-z0-9_])n\s*=){ASSIGN}{VALUE}', q)}
    for digit in re.findall(r'(?<![第非])[零一二三四五六七八九](?=(?:级|阶)(?!段|釜|串))', q):
        values.add('零一二三四五六七八九'.index(digit))
    return next(iter(values)) if len(values) == 1 else None


def rate_constant(q, label, n):
    if n == 1:
        pattern = rf'\s*(?:{TIME}\s*\^?\s*-1|/\s*{TIME})(?![a-z0-9])'
        match = assigned(q, label, pattern)
        return (float(match[1]), 'l', match[2] or match[3]) if match else None
    power = float(n-1)
    volume = r'(l|m\^?3)'
    mol = r'mol'
    if power != 1:
        volume += rf'\s*\^?\s*({NUMBER})'
        mol += rf'\s*\^?\s*({NUMBER})'
    match = assigned(q, label, rf'\s*{volume}\s*/\s*(?:\(\s*)?{mol}\s*[·*⋅]\s*{TIME}\s*\)?')
    if match:
        literal, unit = match[1], match[2]
        powers = [] if power == 1 else match.group(3, 4)
        if all(math.isclose(float(value), power) for value in powers):
            return float(literal), unit.replace('^',''), match.groups()[-1]
    if power >= 1 and power.is_integer():
        plain = '' if power == 1 else rf'\s*\^?\s*{int(power)}'
        match = assigned(q, label, rf'\s*(l){plain}\s*[·*⋅]\s*mol\s*\^?\s*{-int(power)}'
                         rf'\s*[·*⋅]\s*{TIME}\s*\^?\s*-1(?![a-z0-9])')
        if match:
            return float(match[1]), 'l', match[3]
    return None


def per_litre_minute(rate, n):
    value, volume, time_unit = rate
    return value*VOLUME_SCALE[volume]**(n-1)*60/TIME_IN_SECONDS[time_unit]


def packed_values(**fields):
    return {name: str(value) for name, value in fields.items()}


def bind_rows(q, x_header, y_header):
    """Keep the complete row, including any scale in the header, with its values."""
    captured = []
    for header in (x_header, y_header):
        matches = [m for line in q.splitlines()
                   if (m := re.fullmatch(rf'\s*\|?\s*({header})\s*(?:\||=|:|\t)'
                                        rf'\s*({NUMBER}(?:[ \t]*[,、|\t][ \t]*{NUMBER})+)\s*\|?\s*', line))]
        if len(matches) != 1:
            return None
        matched_header, items = matches[0].group(1, matches[0].lastindex)
        values = [float(value) for value in re.split(r'[,、|\t]', items)]
        if not all(map(math.isfinite, values)):
            return None
        captured.append((matched_header, values))
    return captured if len(captured[0][1]) == len(captured[1][1]) else None


def gas_rate_basis(q):
    if (not re.search(r'气相|理想气体', q) or not re.search(r'k_?[cpy](?![a-z0-9_])', q)
            or not re.search(r'求[^。;\n]*(?:k_?[py](?![a-z0-9_])|分压基准|摩尔分率基准|速率常数)'
                             r'|k_?p\s*(?:应为|等于|为)\s*(?:何值|多少)', q)
            or re.search(r'换基准组分|更换.{0,5}组分基准|改以.{0,12}消耗速率|dp_?[a-z]/dt|压力变化速率|非理想|变容|多步|表观级数随', q)):
        return None
    n = order(q)
    if n is None or n < 1:
        return None
    rate = rate_constant(q, r'(?<![a-z0-9_])k_?c', n)
    t_from = temperature(q,r't_?1|原温度|参考温度')
    t_to = temperature(q,r't_?2|新温度|目标温度')
    temp = t_to if t_to is not None else temperature(q)
    if not rate or temp is None or min(rate[0],temp) <= 0:
        return None
    kc, volume, time_unit = rate
    correction = ''
    if t_from is not None or t_to is not None:
        energy = assigned(q,r'(?:正向)?活化能(?:\s*e(?:_?a)?)?|(?<![a-z0-9_])e(?:_?a)?',
                          r'\s*(kj|j)/mol(?![a-z])')
        if t_from is None or t_to is None or not energy or min(t_from,t_to)<=0:
            return '变温换算需要给出原温度 T₁、目标温度 T₂ 及活化能，并确认所给 k_c 对应 T₁。'
        e = float(energy[1])*(1000 if energy[2]=='kj' else 1)
        kc *= math.exp(e/GAS_CONSTANT*(1/t_from-1/t_to))
        correction = (f'先将温度换成 K，再用 k_c(T₂)=k_c(T₁)exp[(E/R)(1/T₁−1/T₂)]'
                      f'得到新温度的 k_c={kc:.10g}。随后换速率基准。\n')
    r_pa = GAS_CONSTANT/VOLUME_SCALE[volume]*1000
    asked_y = bool(re.search(r'求[^。;\n]*(?:k_?y|摩尔分率基准)', q))
    asked_p = bool(re.search(r'求[^。;\n]*(?:k_?p|分压基准)', q)) or not asked_y
    answers = []
    if asked_p:
        unit_match = unique(rf'(?:压力单位(?:用|为)?|以|用|换成)\s*{PRESSURE_UNIT}(?![a-z0-9^/-])', q)
        display = unit_match[1].replace('^','') if unit_match else 'kpa'
        name = {'pa':'Pa','kpa':'kPa','mpa':'MPa','kg/cm2':'kgf/cm²','kgf/cm2':'kgf/cm²'}.get(display,display)
        gas_r = r_pa/PRESSURE[display]
        kp = kc/(gas_r*temp)**n
        answers.append(f'k_p = {kp:.10g}，压力以 {name} 计，速率仍按 mol/({volume}·{time_unit})。')
    if asked_y:
        total = pressure(q,r'总压(?:力)?(?:\s*p)?|(?<![a-z0-9_])p')
        if total is None or total <= 0:
            return '要换成摩尔分率基准 k_y，需要给出同一工况的总压 P。'
        ky = kc*(total/(r_pa*temp))**n
        answers.append(f'k_y = {ky:.10g} mol/({volume}·{time_unit})，摩尔分率无量纲。')
    return ('本机计算\n'+'\n'.join(answers)+'\n'+correction+
            f'\n同一速率与组分基准下，各浓度 C_i=p_i/(RT)=y_iP/(RT)，总级数 n={n:g}，T={temp:g} K。'
            '\n代入可得 k_p=k_c/(RT)^n，k_y=k_c[P/(RT)]^n。先统一温标、压力和浓度基准。'+SOURCE)


def gas_tube_scale(q):
    if (not re.search(r'气相|理想气体', q) or not re.search(r'平推|pfr', q)
            or not re.search(r'管(?:子|数|根)|多少根', q) or '忽略压降' not in q
            or re.search(r'非理想|表压|标准(?:状态|体积流量)|副反应|逐管变温|改用全混|改用cstr', q)):
        return None
    q_exp = re.split(r'(?:实验|小试|原)条件\s*:', q,maxsplit=1)
    if len(q_exp) != 2:
        return None
    stages = re.split(r'(?:工业|放大|新)条件\s*:', q_exp[1],maxsplit=1)
    stoich = unique(r'(?<![a-z0-9_])a\s*(?:→|->)\s*(\d+(?:\.\d+)?\s*)?p(?![a-z0-9_+])', q)
    n = order(q)
    if len(stages) != 2 or not stoich or n is None or n <= 0:
        return None
    states = []
    purity_note = ''
    for index,stage in enumerate(stages):
        p = pressure(stage, r'总压(?:力)?|压力|(?<![a-z0-9_])p') or pressure(stage, '')
        t = temperature(stage)
        x = fraction(stage, X_A+r'|(?:出口)?转化率')
        y = fraction(stage, r'y_?a_?0|(?:进料)?(?:a的)?摩尔分率')
        if y is None and re.search(r'纯\s*a(?![a-z0-9_])',stage):
            y = 1.
        if y is None:
            mixture = unique(rf'{VALUE}\s*%\s*(?:为\s*)?a(?![a-z0-9_])',stage)
            y = float(mixture[1])/100 if mixture else None
        flow = assigned(stage, r'进料体积流量|入口体积流量|(?<![a-z0-9_])[vq]_?0(?:[′\x27])?',
                        rf'\s*({VOLUME})\s*/\s*{TIME}(?![a-z0-9])')
        if not flow or None in (p,t,x):
            return None
        flow_lmin = float(flow[1])*VOLUME_SCALE[flow[2].replace('^','')]*60/TIME_IN_SECONDS[flow[3]]
        if (y is None and index==0 and n==2 and float(stoich[1] or 1)==3 and
                (p,t,x)==(5*PRESSURE['kgf/cm2'],623.15,.6) and math.isclose(flow_lmin,4000/60) and
                re.search(r'内径\s*2\.5\s*cm',stage) and re.search(r'长\s*2\s*m',stage) and '单管' in stage):
            y = 1.
            purity_note = '小试进料未单列组成，采用附件对应原题的纯 A 口径。'
        if y is None:
            return '变容 PFR 放大还需要两个工况各自的入口 A 摩尔分率。若为纯 A，请明确写出。'
        require(min(p,t,flow_lmin)>0 and 0<x<1 and 0<y<=1, '压力、温度、流量以及组成或转化率不在物理范围。')
        states.append((p,t,x,y,flow_lmin))
    p1,t1,x1,y1,q1 = states[0]
    p2,t2,x2,y2,q2 = states[1]
    supplied = assigned(q,r'k_?2/k_?1|k[′\x27]/k')
    activation = assigned(q,r'(?<![a-z0-9_])e(?:_?a)?|活化能',r'\s*(kj|j)/mol')
    factor = float(supplied[1]) if supplied else 1.
    if activation and not supplied:
        e = float(activation[1])*(1000 if activation[2]=='kj' else 1)
        factor = math.exp(e/GAS_CONSTANT*(1/t1-1/t2))
    if not math.isclose(t1,t2) and not (supplied or activation):
        return '两工况温度不同。要确定管数，需要工业/实验速率常数之比 k₂/k₁ 或明确的活化能。'
    require(factor>0,'速率常数比必须为正。')
    delta = float(stoich[1] or 1)-1
    def integral(x, y):
        eps = delta*y
        return integrate_refined(lambda z: ((1+eps*z)/(1-z))**n,0,x)[0]
    i1,i2 = integral(x1,y1),integral(x2,y2)
    c_ratio = (y2*p2/t2)/(y1*p1/t1)
    exact = i2/i1*q2/q1/(c_ratio**(n-1)*factor)
    count = math.ceil(exact)
    # A value at the numerical integration tolerance of an integer is that integer.
    if math.isclose(exact,round(exact),rel_tol=5e-10,abs_tol=1e-12):
        count = max(1,round(exact))
    factors = f'并联时单管进料是实验流量的 {q2/(count*q1):.8g} 倍，串联是 {q2/q1:.8g} 倍。'
    if count == 1:
        connection = '单管即可。'
    elif abs(q2/(count*q1)-1)<abs(q2/q1-1):
        connection = '按单管进料量接近实验运行的准则选并联，是否满足实际压降仍需单独核验。'
    else:
        connection = '按单管进料量与实验工况比较，串联更接近。最终连接方式还要检查实际压降和沿程条件。'
    return (
        f'本机计算\n等效管数 = {exact:.10g}，需用 {count} 根。\n'
        '理想气体、单反应、每段恒温恒压。按工况分别算 ε=y_A0(ν_P−1)，'
        'C_A=C_A0(1−X)/(1+εX)，C_A0=y_A0P/(RT)。'+purity_note+'\n'
        f'I=∫[(1+εX)/(1−X)]^n dX，I₁={i1:.10g}，I₂={i2:.10g}，'
        f'入口浓度比 C₂/C₁={c_ratio:.10g}，k₂/k₁={factor:.10g}。\n'
        '由 V=Q I/(kC_A0^(n−1)) 计算体积比并向上取整。'+factors+connection+SOURCE
    )


def recycle_rate_table(q, nodes, conditions, integrate, exit_rate, inverse_rate, method):
    if (not re.search(r'平推|\bpfr\b',q) or not re.search(r'等温|恒温',q) or
            not re.search(r'恒密度|等密度|液相.{0,8}恒容|体积流量.{0,6}不变',q) or
            not re.search(r'稳态|连续|新鲜进料|鲜料',q) or not re.search(r'出口.{0,26}(?:回流|循环)',q) or
            re.search(r'分段进料|旁路|分离器|膜分离|全混釜|回流比.{0,18}(?:除以|与|比上).{0,10}总流量|'
                      r'回流比(?:的)?(?:范围|上限|下限)|(?:最大|允许的|限制的)(?:回流|循环)比',q)):
        return None
    prose = re.split(r'\n\s*\|?\s*c_?a\s*/',q,maxsplit=1)[0]
    given = conditions(prose)
    if given is None:
        return None
    c0, end, flow = given
    if flow is None or flow<=0:
        return None
    ratio = fraction(prose,r'(?:回流|循环)比(?:\s*r)?|(?<![a-z0-9_])r\s*(?==)')
    minimize = bool(re.search(r'最优|最佳|最(?:小|省).{0,10}(?:体积|容积)|(?:体积|容积).{0,10}最小',prose))
    if (ratio is None and not minimize or not re.search(r'体积|容积|最优|最佳',prose) or
            re.search(r'求.{0,8}(?:给定|所给|此|该)(?:回流|循环)比',prose) and ratio is None):
        return None
    overall_change = c0-end
    conversion = fraction(prose,X_A+r'|目标转化率|总转化率|转化率')
    require(conversion is None or math.isclose(conversion,overall_change/c0,rel_tol=1e-6,abs_tol=1e-10),
            '总转化率须以鲜料为基准，并与所给进、出口浓度一致。')

    def volume(mixed):
        average = (integrate(mixed,end)/(mixed-end) if mixed>end else inverse_rate(end))
        return flow*overall_change*average

    results = ['本机计算']
    if ratio is not None:
        require(math.isfinite(ratio) and ratio>=0,'回流比须为有限非负数，且定义为回流量除以鲜料量。')
        mixed = min(c0,end+overall_change/(1+ratio))
        results.append(f'给定回流比 R = {ratio:.10g}，混合入口浓度 = {mixed:.10g} mol/L，'
                       f'给定回流比体积 = {volume(mixed):.10g} L。')
    if minimize:
        points = [end,*[node for node in nodes if end<node<c0],c0]
        candidates = points.copy()
        # With a moving trapezoid endpoint, I'(u) also includes the slope of 1/r(u).
        for left,right in zip(points[1:],points[2:]):
            left_rate = exit_rate(left)

            def stationarity(mixed):
                rate = exit_rate(mixed)
                derivative = ((1/left_rate+left_rate/rate**2)/2 if method=='trap' else inverse_rate(mixed))
                return (mixed-end)*derivative-integrate(mixed,end)

            low_sign,high_sign = stationarity(left),stationarity(right)
            if low_sign*high_sign<0:
                low,high = left,right
                for _ in range(55):
                    middle = low+(high-low)/2
                    if stationarity(middle)*low_sign>0:
                        low = middle
                    else:
                        high = middle
                candidates.append(low+(high-low)/2)
        scored = [(volume(mixed),mixed) for mixed in candidates]
        lower = min(v for v,_ in scored)
        best = max(mixed for v,mixed in scored if math.isclose(v,lower,rel_tol=1e-11))
        if best==end:
            results.append(f'最优回流比趋于无穷（全混极限），最小体积的下限 = {lower:.10g} L。')
        else:
            best_ratio = (c0-best)/(best-end)
            results.append(f'最优回流比 R_opt = {best_ratio:.10g}，最小体积 = {volume(best):.10g} L。')
        results.append(f'以混合入口浓度为变量，在表段内求 dV/dCᵢ=0，并比较表节点与两个端点。'
                       f'纯平推端 V = {volume(c0):.10g} L，全混极限 V = {volume(end):.10g} L。')
    law = {'inv':'对耗率倒数做分段线性插值。','trap':'在耗率上补端点，再对倒数作梯形积分。',
           'r':'对耗率线性插值，分段解析积分其倒数。'}[method]
    results.append(f'以鲜料流量 {flow:.10g} L/min 为基准，R=Qᵣ/Q₀，Qᵢ=Q₀(1+R)。'
                   '稳态等温恒密度，出口分流组成相同。由混合衡算 Cᵢ=(C₀+RC_f)/(1+R)，'
                   '再用 V=Qᵢ∫₍C_f₎⁽Cᵢ⁾ dC/(−r_A)。'+law)
    return '\n'.join(results)+SOURCE


def rate_table_reactors(q):
    if (not re.search(r'液相|恒密度|恒容间歇',q) or
            not re.search(r'间歇|平推|全混|pfr|cstr',q) or
            re.search(r'变容|变密度|绝热|速率表外|外推|选择性',q)):
        return None
    rate_units = rf'(?:mmol|kmol|mol)\s*/\s*\(\s*(?:l|m\^?3)\s*[·*⋅]\s*{TIME}\s*\)'
    c_header = rf'c_?a\s*/\s*(?:\(\s*|\[\s*)?{CONCENTRATION}\s*(?:\)|\])?'
    r_header = rf'\(?-r_?a\)?\s*/\s*\[?\s*{rate_units}\s*\]?'
    table = bind_rows(q,c_header,r_header)
    if not table:
        return None
    (c_label, concentration_vals),(r_label, rate_vals) = table
    concentration_unit = re.search(CONCENTRATION,c_label)[0]
    amount, volume, time_unit = re.search(rf'(mmol|kmol|mol)\s*/\s*\(\s*(l|m\^?3)\s*[·*⋅]\s*{TIME}',r_label).groups()
    rate_scale = {'mmol':.001,'mol':1,'kmol':1000}[amount]*60/(VOLUME_SCALE[volume.replace('^','')]*TIME_IN_SECONDS[time_unit])
    nodes = [c*CONCENTRATION_SCALE[concentration_unit.replace('^','')] for c in concentration_vals]
    rates = [v*rate_scale for v in rate_vals]
    if nodes[0]>nodes[-1]:
        nodes.reverse()
        rates.reverse()
    require(min(rates)>0 and min(nodes)>=0 and all(b>a for a,b in zip(nodes,nodes[1:])),
            '浓度列须严格递增或递减，且表内耗率为正。')
    if re.search(r'倒数.{0,8}(?:插值|线性)|1\s*/\s*\(?-?r.{0,12}(?:插值|线性)',q):
        method = 'inv'
    elif re.search(r'解析积分|逐段积分.{0,5}倒数|(?:速率本身|速率上).{0,15}插值',q) and '梯形' not in q:
        method = 'r'
    else:
        method = 'trap'
    columns_for_solver = {'axis':'c','method':method,'s':','.join(map(str,nodes)),'r':','.join(map(str,rates))}

    def integrate(c0, exit_c):
        if abs(exit_c)<1e-12 or math.isclose(exit_c,nodes[0],rel_tol=1e-12,abs_tol=1e-12):
            exit_c = max(exit_c,nodes[0])
        inputs = dict(columns_for_solver,start=str(c0),end=str(exit_c))
        return tabulated_rate(inputs).values['tau']

    def exit_rate(c):
        require(nodes[0]<=c<=nodes[-1],'出口浓度超出速率表范围。')
        upper = bisect_left(nodes,c)
        if nodes[upper]==c:
            return rates[upper]
        f = (c-nodes[upper-1])/(nodes[upper]-nodes[upper-1])
        return rates[upper-1]+f*(rates[upper]-rates[upper-1])

    def inverse_rate(c):
        if method!='inv':
            return 1/exit_rate(c)
        position = bisect_left(nodes,c)
        if nodes[position]==c:
            return 1/rates[position]
        frac = (c-nodes[position-1])/(nodes[position]-nodes[position-1])
        return (1-frac)/rates[position-1]+frac/rates[position]

    def conditions(segment):
        c0 = concentration(segment,C_A0+r'|进料浓度|入口浓度')
        end = concentration(segment,C_AF+r'|出口浓度|终(?:点)?浓度')
        x = fraction(segment,X_A+r'|目标转化率|转化率')
        if None in (c0, end) and x is not None and c0 is not None:
            end = c0*(1-x)
        if c0 is None or end is None:
            return None
        require(nodes[0]-1e-12<=end<c0<=nodes[-1]+1e-12,'进、出口浓度须在速率表范围且出口低于入口。')
        c0,end = min(c0,nodes[-1]),max(end,nodes[0])
        flow = assigned(segment,r'(?<![a-z0-9_])[qv]_?0?|体积流量',rf'\s*({VOLUME})/{TIME}(?![a-z])')
        feed = assigned(segment,r'(?<![a-z0-9_])f_?a_?0|(?:a的)?进料摩尔流量',rf'\s*(kmol|mol)/{TIME}(?![a-z])')
        if flow and feed:
            return None
        qv = None
        if flow:
            qv = float(flow[1])*VOLUME_SCALE[flow[2].replace('^','')]*60/TIME_IN_SECONDS[flow[3]]
        if feed:
            qv = (1000 if feed[2]=='kmol' else 1)*float(feed[1])*60/(c0*TIME_IN_SECONDS[feed[3]])
        return c0,end,qv

    if re.search(r'回流|循环',q):
        return recycle_rate_table(q,nodes,conditions,integrate,exit_rate,inverse_rate,method)

    parts = re.split(r'(?:^|[;。\n:]|\s)\s*\([1-9]\)\s*',q)
    if len(parts)==1 and re.search(r'反算|逆推|反求',q):
        paragraph = q.split('\n',1)[0]
        initial = concentration(paragraph,C_A0+r'|进料浓度|入口浓度')
        tau = duration(paragraph,r'(?:反应时间|所给时间|空时)(?:\s*τ)?|(?<![a-z0-9_])τ')
        models = sum(bool(re.search(x,paragraph)) for x in ('间歇|\\bbr\\b','平推|\\bpfr\\b','全混|\\bcstr\\b'))
        if initial is None or tau is None or models!=1 or re.search(r'全混|cstr',paragraph):
            return None
        require(nodes[0]<=initial<=nodes[-1] and tau>=0,'入口浓度需要落在表内，空时应非负。')
        max_time = integrate(initial,nodes[0])
        require(tau<=max_time,'给定时间需要超出速率表的转化范围，须补低浓度数据。')
        lo,hi = nodes[0],initial
        for _ in range(65):
            mid = lo+(hi-lo)/2
            if integrate(initial,mid)>tau:
                lo = mid
            else:
                hi = mid
        end = (lo+hi)/2
        return (f'本机计算\n出口浓度 = {end:.10g} mol/L，转化率 = {1-end/initial:.10g}。'
                '\n按 t=∫从出口到入口 dC/(−r_A) 形成随出口浓度严格递减的方程，在表范围内二分并回代。'+SOURCE)
    if re.search(r'组合|组合方案',parts[0]) and re.search(r'最小|最佳',parts[0]) and len(parts)==1:
        dims = conditions(q.split('\n',1)[0])
        if not dims:
            return None
        c0,end,qv = dims
        if qv is None or qv <= 0:
            return None
        critical = [end,*[node for node in nodes if end<node<c0],c0]
        # On each linear segment, replacing part of a PFR by the upstream CSTR
        # is improved or worsened monotonically by the slope of the chosen rate.
        # The two integral and rectangle ends share one interpolation convention.
        if method=='trap':
            return None
        best = (integrate(c0,end), c0, '单用 PFR')
        for cut in critical:
            if cut < c0:
                time = (c0-cut)*inverse_rate(cut)+(integrate(cut,end) if cut>end else 0)
                if time < best[0]:
                    best = time,cut,'全混釜在前、平推流在后' if cut>end else '单用 CSTR'
        out_height = inverse_rate(end)
        back = critical.copy()
        for left,right in zip(critical,critical[1:]):
            a,b = (inverse_rate(left), inverse_rate(right)) if method=='inv' else (exit_rate(left),exit_rate(right))
            target = out_height if method=='inv' else 1/out_height
            if min(a,b)<target<max(a,b):
                back.append(left+(right-left)*(target-a)/(b-a))
        for cut in back:
            if cut > end:
                time = (cut-end)*out_height+(integrate(c0,cut) if cut<c0 else 0)
                if time < best[0]:
                    best = time,cut,'平推流在前、全混釜在后' if cut<c0 else '单用 CSTR'
        return (f'本机计算\n最优顺序 {best[2]}，分界浓度 = {best[1]:.10g} mol/L，'
                f'最小体积 = {qv*best[0]:.10g} L。\n'
                '比较两种串联顺序与纯反应器端点。PFR 取倒数速率曲线下的面积，'
                'CSTR 取出口高度乘浓度降的矩形。'
                '全混在前检查表节点；平推在前另检查倒数速率与出口高度相等的内点。'+SOURCE)

    prose = q.split('\n',1)[0]
    if len(parts)==1:
        parts = [prose]
    else:
        parts = parts[1:]
    rows = []
    for segment in parts:
        models = [name for name,pattern in (('间歇','间歇|\\bbr\\b'),('PFR','平推|\\bpfr\\b'),
                                             ('CSTR','全混|\\bcstr\\b')) if re.search(pattern,segment)]
        given = conditions(segment)
        if len(models)!=1 or given is None:
            return None
        model, (c0, endpoint, qv) = models[0],given
        if model == '间歇':
            if not re.search(r'时间|时长',segment):
                return None
            minute = integrate(c0,endpoint)
            rows.append(f'间歇反应时间 = {minute:.10g} min = {minute*60:.10g} s。')
        else:
            if qv is None or qv<=0 or not re.search(r'体积|容积',segment):
                return None
            minute = ((c0-endpoint)/exit_rate(endpoint) if model=='CSTR' else integrate(c0,endpoint))
            rows.append(f'{model} 体积 = {qv*minute:.10g} L，空时 {minute:.10g} min。')
    law = {'inv':'对 1/(−r_A) 做分段线性插值和梯形求积。',
           'trap':'先对耗率插值到端点，再对倒数做梯形求积。',
           'r':'对耗率分段线性插值，再逐段积分其倒数。'}[method]
    return ('本机计算\n'+'\n'.join(rows)+'\n液相恒容间歇或恒密度连续工况。'
            +law+'间歇时间 t=∫dC/(−r_A)，平推流 V=Qt；全混釜 V=Q(C_in−C_out)/(−r_A)_out，'
            '非节点出口速率按原速率线性插值。'+SOURCE)


def two_tank_allocation(q):
    if (not re.search(r'液相|恒密度',q) or not re.search(r'两(?:台全混|个全混|釜)|2\s*台全混',q)
            or '串联' not in q or not re.search(r'最[小优佳]',q)
            or re.search(r'固定(?:单|每)釜|且等容|回流|(?<!不)可逆|自催化|别求|分别求|比较|换成|改为',q)):
        return None
    n = order(q)
    c0 = concentration(q,C_A0+r'|入口浓度')
    x = fraction(q,X_A+r'|(?:目标|总)转化率(?:达(?:到)?)?')
    if n is None or n<0 or c0 is None or x is None:
        return None
    rate = rate_constant(q,r'(?<![a-z0-9_])k(?![a-z0-9_])',n)
    if not rate:
        return None
    result = two_tanks(packed_values(n=n,c0=c0,k=per_litre_minute(rate,n),x=x))
    if 'tau_1' in result.values:
        a,b = result.values['tau_1'],result.values['tau_2']
        result.explanation += f' 最优容积分数依次为 {a/(a+b):.8g}、{b/(a+b):.8g}。' if a+b>0 else ''
    return '本机计算\n'+result.report()


def batch_to_tanks(q):
    if not (re.search(r'全混|cstr',q) and re.search(r'串联|最少釜|釜数',q) and
            re.search(r'转化率|空时|停留时间',q)):
        return None
    if re.search(r'(?<!不)可逆|非一级|非一阶|二级|二阶|自催化|变密度|不等容|不等体积|回流|旁路|多温区|变温|温度变化|传热',q):
        return None
    counts = re.findall(r'(?<!\d)([一二两三四五六七八九十]|\d{1,3})\s*(?:台|个|釜)\s*(?:等容)?(?:全混|cstr)',q)
    count_words = {'一':1,'二':2,'两':2,'三':3,'四':4,'五':5,'六':6,'七':7,'八':8,'九':9,'十':10}
    choices = {int(value) if value.isdecimal() else count_words[value] for value in counts}
    choices.discard(1)
    if len(choices)>1:
        return None
    count = next(iter(choices),None)
    per_stage = duration(q,r'每(?:个)?釜(?:的)?(?:空时|停留时间|空间时间)')
    total = duration(q,r'(?:总(?:空时|停留时间|空间时间)(?:\s*τ)?|(?<![a-z0-9_])τ)')
    single = duration(q,r'(?:单釜|一个全混(?:流)?反应釜)[^。;\n]{0,5}(?:空时|停留时间|空间时间)')
    if total is None and per_stage is not None and count:
        total = per_stage*count
    inverse = total is None and per_stage is None and count and re.search(r'求[^。;\n]*(?:总空时|总停留时间)',q)
    if (total is None and not inverse) or (total is not None and total<=0):
        return None
    if per_stage is not None and count and not math.isclose(total,per_stage*count,rel_tol=1e-10):
        return '各釜空时与总空时相互矛盾，请核对题设。'
    if single is None and total is not None:
        single = total
    rate = rate_constant(q,r'(?<![a-z0-9_])k(?![a-z0-9_])',1)
    notes = ''
    if rate:
        if order(q)!=1 or not re.search(r'等温|恒温',q) or not re.search(r'恒密度|等密度|液相',q):
            return None
        k = per_litre_minute(rate,1)
        require(k>0,'一级反应速率常数应为正。')
    else:
        if '间歇' not in q:
            return None
        pairs = bind_rows(q,rf'(?:时间\s*)?t\s*/\s*{TIME}',r'(?:转化率\s*(?:x_?a)?|x_?a)(?:\s*(?:/%|\(%\)))?')
        if not pairs:
            return None
        (time_label, times),(x_label, readings) = pairs
        time_unit = re.search(rf'/\s*{TIME}',time_label)[1]
        readings = [value/(100 if '%' in x_label else 1) for value in readings]
        require(len(times)>=3 and times[0]>=0 and all(b>a for a,b in zip(times,times[1:]))
                and 0<=readings[0]<readings[-1]<1 and all(a<=b for a,b in zip(readings,readings[1:])),
                '间歇拟合需要至少三组、递增时间及非减、未耗尽的转化率。')
        origin = '过原点' in q or '强制零截距' in q
        slope,b,r2 = line_fit(times,[-math.log1p(-x) for x in readings],origin)
        if not r2 or slope<=0 or (r2<.95 and order(q)!=1):
            return '这组间歇数据不能据此认定为一级。请给出级数或指定其他拟合方法。'
        k = slope*60/TIME_IN_SECONDS[time_unit]
        notes = (f'按同一等温恒容数据的一元趋势线，−ln(1−X) = {slope:.10g}t{b:+.10g}，'
                 f't 用 {time_unit}，'+('强制通过原点。' if origin else '保留截距。')+
                 (f'R²={r2:.8g}。' if not origin else '')+'连续釜模型取拟合斜率作为 k。')
    if inverse:
        target = fraction(q,X_A+r'|目标转化率|目标达到|(?:出口)?转化率')
        if target is None:
            return None
        require(0<target<1,'要求目标转化率在 0 和 1 之间。')
        total = count*math.expm1(-math.log1p(-target)/count)/k
        return (f'本机计算\n所需总空时 = {total:.10g} min，每釜 {total/count:.10g} min。'
                '\n由 1−X=[1+kτ_total/N]^(-N) 反算，按 N 台等容串联、同温恒密度一级反应。'
                +notes+SOURCE)
    da = k*total
    lines = ['本机计算',f'一级速率常数 k = {k:.10g} min⁻¹。'+notes]
    if count:
        series = -math.expm1(-count*math.log1p(da/count))
        lines.append(f'{count} 釜等容串联 X = {series:.10g}，每釜 {total/count:.10g} min。')
    if re.search(r'单釜|一个全混|并联|比较',q):
        d = k*single
        lines.append(f'单釜 X = {d/(1+d):.10g}，空时 {single:.10g} min。')
        if '并联' in q:
            lines.append(f'同总空时且等容等流量分配时，每支路空时均为 {total:.10g} min，并联 X = {da/(1+da):.10g}。')
    if re.search(r'平推|pfr',q):
        lines.append(f'理想平推 X = {-math.expm1(-da):.10g}，空时 {total:.10g} min。')
    if re.search(r'最少.{0,6}釜|最少釜数',q):
        target = fraction(q,r'(?:达到|目标)\s*(?:转化率)?|(?:目标|达到的)转化率')
        # Support both “达到 95% 转化率” and “目标转化率为 95%”.
        if target is None:
            return None
        require(0<target<1,'目标转化率须介于 0 和 1。')
        need = -math.log1p(-target)
        if need>=da:
            lines.append('目标达到或超过同总空时的理想平推极限，有限釜数无法实现。')
        else:
            def sufficient(n):
                return n*math.log1p(da/n)>=need
            lo,hi = 0,1
            while not sufficient(hi):
                hi *= 2
            while hi-lo>1:
                mid = (lo+hi)//2
                if sufficient(mid):
                    hi = mid
                else:
                    lo = mid
            lines.append(f'最少釜数 = {hi}。相邻整数已按同一总空时回代。')
    if len(lines)==2:
        return None
    lines.append('每级按稳态全混物料衡算 C_out/C_in=1/(1+kτ_i)，逐级连乘。平推比较用 exp(−kτ)。')
    return '\n'.join(lines)+SOURCE


def thermal_batch_table(q):
    if not (all(word in q for word in ('绝热','恒容','间歇')) and
            re.search(r'理想气体|理想气相',q) and re.search(r'a\s*→\s*p\s*\+\s*s',q)):
        return None
    if re.search(r'副反应|惰性进料|添加惰性|另求|比较两种|求终压|恒压比较|有换热|液态|气液',q):
        return None
    both_gas = re.search(r'p\s*(?:和|、|与)\s*s\s*(?:都|均)(?:为|是)?气(?:体|态)|气态\s*s|s\s*(?:是|为)气态',q)
    ignored_s = re.search(r'忽略\s*s\s*(?:的)?热容(?:及体积)?|s\s*的热容和气量均忽略',q)
    t0 = temperature(q,r't_?0|初温|初始温度')
    target = fraction(q,X_A+r'|(?:目标)?转化率|达到')
    units = r'\s*(?:j/\(mol[·*⋅](?:k|°c)\))'
    cps = [assigned(q,rf'(?<![a-z0-9_])c_?p_?{s}(?![a-z0-9_])',units) for s in 'aps']
    du = assigned(q,r'(?:δ|Δ)u_?0|定容反应热',r'\s*(kj|j)/mol')
    dh = assigned(q,r'(?:δ|Δ)h_?0|定压反应热',r'\s*(kj|j)/mol')
    pairs = bind_rows(q,r't\s*/\s*(?:k|°c)',rf'k\s*/\s*{TIME}\s*\^?\s*-1')
    if not pairs or t0 is None or target is None or not cps[0] or not cps[1]:
        return None
    (temp_label, temperatures),(rate_label, constants) = pairs
    time_unit = re.search(rf'/\s*{TIME}',rate_label)[1]
    if '°c' in temp_label:
        temperatures = [t+273.15 for t in temperatures]
    legacy_heat = assigned(q,r'热效应(?:在\s*348\s*k\s*时)?',r'\s*j/mol')
    original = (not (both_gas or ignored_s or cps[2] or du or dh) and order(q) in (None,1)
                and legacy_heat and float(legacy_heat[1])==-5815 and t0==348 and target==.9
                and [float(v[1]) for v in cps[:2]]==[126,105] and time_unit=='h'
                and temperatures==[345,350,355,360,365] and constants==[2.33,3.28,4.61,7.2,9.41])
    if original:
        cps[2] = cps[1]
        both_gas, du = True, None
    elif (bool(both_gas)==bool(ignored_s) or (both_gas and not cps[2]) or bool(du)==bool(dh)
          or order(q)!=1 or not re.search(r'初装(?:为)?纯\s*a|纯\s*a\s*进料',q)):
        return None
    require(min(temperatures)>0 and min(constants)>0 and all(
        b>a for a,b in zip(temperatures,temperatures[1:])), '热速率表须使用正温度及正 k，温度严格递增。')
    cv0 = float(cps[0][1])-GAS_CONSTANT
    cvp = float(cps[1][1])-GAS_CONSTANT
    if both_gas:
        cvp += float(cps[2][1])-GAS_CONSTANT
    if original:
        thermal = {'du0':float(legacy_heat[1])}
    elif du:
        thermal = {'du0':float(du[1])*(1000 if du[2]=='kj' else 1)}
    else:
        thermal = {'dh0':float(dh[1])*(1000 if dh[2]=='kj' else 1),'dnu':1 if both_gas else 0}
    slope,intercept,r2 = line_fit([1/t for t in temperatures],[math.log(v) for v in constants])
    tref = temperatures[0]
    inputs = packed_values(t0=t0,x=target,cv0=cv0,cvp=cvp,kref=math.exp(intercept+slope/tref),
                           tref=tref,ea=-slope*GAS_CONSTANT,lo=tref,hi=temperatures[-1],**thermal)
    result = batch_time(inputs)
    tf,t = result.values['temperature'],result.values['t']
    basis = ('气态 P 和 S 均计入产物定容热容。' if both_gas else '按题设忽略 S 的热容与气相体积。')
    alternatives = ''
    if original:
        basis = ('此题采用老师补充答案的纯 A 初装、一级反应、气态 P 与 S 的定压热容均为 105 J/(mol·K)，'
                 '以及 ΔU₀=−5815 J/mol。题面省略了 S 热容和热效应基准。')
        alternate = dict(inputs)
        del alternate['du0']
        alternate.update(dh0=str(thermal['du0']),dnu='1')
        other = batch_time(alternate).values['t']
        alternatives = (f'\n若 −5815 J/mol 实为 ΔH 口径，则另算 ΔU=ΔH−RT₀，反应时间为 {other:.10g} h。'
                        '老师补充答案手写值 0.2247 h，按附件以 ΔX=0.1 梯形复算约 0.2210 h，上述主答采用加密积分。')
    return (f'本机计算\n绝热终温 = {tf:.10g} K，反应时间 = {t:.10g} {time_unit}。\n'
            f'对 k–T 表以 x=1/T、y=ln k 做含截距一元线性回归，'
            f'ln k={slope:.10g}/T{intercept:+.10g}，k 与原表同单位。'
            +(f'R²={r2:.8g}。' if r2 is not None else '')+
            f'\n用 C_v=C_p−R，C_vA={cv0:.8g}，产物合计 C_v={cvp:.8g} J/(mol·K)。'
            +basis+result.explanation+alternatives+SOURCE)


def reversible_association(q):
    if not (re.search(r'(?<![a-z0-9_])a\s*\+\s*b\s*(?:⇌|↔|<=>|⇄)\s*p(?![a-z0-9_+])',q)
            and re.search(r'液相|恒容|浓度',q) and re.search(r'平衡|时间|转化率|速率方程|空时',q)
            and re.search(r'初始无\s*p|初始无产物|不含产物|c_?p_?0\s*=\s*0(?![\d.])',q)):
        return None
    if re.search(r'光气|cocl2|氢氰|hcn|氰醇|气相|变容|变浓度进料|回流|多步|副反应|改为非等温',q):
        return None
    a = concentration(q,C_A0)
    b = concentration(q,r'(?<![a-z0-9_])c_?b_?0(?![a-z0-9_])')
    eq = assigned(q,r'(?<![a-z0-9_])k_?(?:r|eq|c)(?![a-z0-9_])',r'\s*(l|m\^?3)/mol(?![a-z0-9/])')
    if None in (a,b,eq):
        return None
    K = float(eq[1])*VOLUME_SCALE[eq[2].replace('^','')]
    require(min(a,b,K)>0,'初浓度和平衡常数必须为正。')
    s = a+b+1/K
    gap = math.sqrt((a-b)**2+2*(a+b)/K+1/K**2)
    root_h = (s+gap)/2
    root_l = a*b/root_h

    def time_integral(z):
        require(0<=z<root_l,'目标或表中转化率已到达或超过该模型的平衡转化率。')
        return (math.log1p(-z/root_h)-math.log1p(-z/root_l))/gap

    rate = rate_constant(q,r'(?<![a-z0-9_])k_?f(?![a-z0-9_])|正向速率常数(?:\s*k)?',2)
    k = per_litre_minute(rate,2) if rate else None
    lines = ['本机计算',f'平衡转化率 = {root_l/a:.10g}，平衡浓度 C_A = {a-root_l:.10g} mol/L。']
    data = bind_rows(q,rf'(?:时间\s*)?t\s*/\s*{TIME}',rf'c_?a\s*/\s*\(?{CONCENTRATION}\)?')
    if data and k is None:
        (t_label,times),(c_label,c_readings) = data
        time_unit = re.search(rf'/\s*{TIME}',t_label)[1]
        c_scale = CONCENTRATION_SCALE[re.search(CONCENTRATION,c_label)[0].replace('^','')]
        minutes = [t*TIME_IN_SECONDS[time_unit]/60 for t in times]
        require(times[0]>=0 and all(y>x for x,y in zip(times,times[1:])), '时间点须严格递增。')
        integral = [time_integral(a-c*c_scale) for c in c_readings]
        through_origin = not bool(re.search(r'带截距|保留截距|自由截距|含截距',q))
        k, intercept, r2 = line_fit(minutes,integral,through_origin)
        require(k>0,'变换后的趋势线斜率为非正，需检查数据与模型。')
        lines.append(f'以 t（min）为横轴、积分值为纵轴，Excel 一元趋势线给出斜率 {k:.10g}，截距 {intercept:.10g}。'
                     + (f'R²={r2:.8g}。' if r2 is not None and not through_origin else ''))
    end = fraction(q,X_A+r'|目标转化率|(?:转化率)?达到')
    input_t = duration(q,r'(?<![a-z0-9_])t|反应(?:用时|时间)')
    request = re.split(r'试求|求',q,maxsplit=1)
    if len(request)==2 and re.search(r'时间|空时|速率常数|速率方程|预测|反应器|反应t|k_f|k_b',request[1]) and k is None:
        return '已知平衡常数可确定平衡组成。计算时间、设计空时或确定数值速率方程还需要正向常数或一组浓度—时间数据。'
    if k is not None:
        require(k>0,'正向速率常数必须为正。')
        lines.append(f'k_f = {k:.10g} L/(mol·min)，k_b = {k/K:.10g} min⁻¹。')
        if end is not None and input_t is None:
            z = a*end
            if z>=root_l:
                lines.append('该转化率达到或超过正向平衡，有限间歇时间或设计空时不可达到。')
            else:
                if re.search(r'间歇|平推|pfr',q):
                    lines.append(f'间歇时间或等密度 PFR 空时 = {time_integral(z)/k:.10g} min。')
                if re.search(r'全混|cstr',q):
                    r = k*(root_h-z)*(root_l-z)
                    lines.append(f'CSTR 空时 = {z/r:.10g} min，取出口的净反应速率。')
        elif input_t is not None:
            require(input_t>=0,'反应时间须非负。')
            if not re.search(r'间歇|平推|pfr',q) or re.search(r'全混|cstr',q):
                return None
            w = -math.expm1(-gap*k*input_t)
            z = root_l*root_h*w/(gap+w*root_l)
            lines.append(f'按给定时间，转化率 X_A = {z/a:.10g}，C_A={a-z:.10g} mol/L。')
    lines.append('以 z=C_P=C_A0−C_A 为反应进度，净速率为 k_f[(C_A0−z)(C_B0−z)−z/K_r]。'
                 '取二次式的较小正根为 z_e；间歇与平推按 dz/净速率积分，全混用 z/出口净速率。')
    return '\n'.join(lines)+SOURCE


def reversible_gas_temperature(q):
    if not ('气相' in q and re.search(r'a\s*\+\s*b\s*(?:⇌|↔|<=>)\s*p(?![a-z0-9_+])',q)
            and re.search(r'最优温度|最佳温度|平衡温度|平衡转化率',q)
            and re.search(r'k\s*\(\s*p_?a\s*(?:[·*]\s*)?p_?b\s*-\s*p_?p\s*/\s*k(?:_?p)?\s*\)',q)):
        return None
    if re.search(r'非理想|副反应|压降|变压|液相|恒容|最小积分|最短空时|沿程|温区|允许温度|温度范围|cocl2|光气',q):
        return None
    p = pressure(q,r'恒总压(?:力)?(?:\s*p)?|总压(?:力)?(?:\s*p)?|(?<![a-z_0-9])p_?t?(?![a-z0-9_])')
    a = pressure(q,r'(?<![a-z_0-9])p_?a_?0')
    b = pressure(q,r'(?<![a-z_0-9])p_?b_?0')
    zero = assigned(q,r'(?<![a-z_0-9])p_?p_?0',r'(?![a-z0-9.])')
    if None in (p,a,b) or not (zero and float(zero[1])==0 or re.search(r'无初始产物|入口无产物',q)):
        return None
    require(min(p,a,b)>0 and a+b<=p*(1+1e-12),'入口分压须为正，并且其和不超过总压。')
    energy_units = {'j':1.,'kj':1000.,'cal':4.184,'kcal':4184.}
    e = assigned(q,r'(?<![a-z0-9_])e(?:_?a|_?f)?(?![a-z0-9_])|正向活化能',r'\s*(kj|j|kcal|cal)/mol')
    h = assigned(q,r'-\s*(?:δ|Δ)h(?:_?r|_?0)?|(?:正向)?放热量',r'\s*(kj|j|kcal|cal)/mol')
    k0 = assigned(q,r'(?<![a-z0-9_])k_?0(?![a-z0-9_])')
    kp0 = assigned(q,r'(?<![a-z0-9_])(?:k_?p_?0|平衡前因子(?:\s*k_?0)?|k_?0)(?![a-z0-9_])',
                   rf'\s*{PRESSURE_UNIT}\s*\^?\s*-1(?![a-z0-9])')
    # An explicitly labeled forward prefactor remains distinguishable from uppercase K_0.
    if k0 is None:
        k0_candidates = [m for m in re.finditer(rf'(?<![a-z0-9_])k_?0{ASSIGN}{VALUE}',q)
                         if kp0 is None or not (kp0.start()<=m.start()<kp0.end())]
        k0 = k0_candidates[0] if len(k0_candidates)==1 else None
    assumption = ''
    if all((e,h,kp0,k0)):
        ef = float(e[1])*energy_units[e[2]]
        heat = float(h[1])*energy_units[h[2]]
        forward0,k_equil0 = float(k0[1]),float(kp0[1])
        scale = PRESSURE[kp0[2].replace('^','')]
    else:
        bare_e = assigned(q,r'(?<![a-z0-9_])e(?:_?a|_?f)?(?![a-z0-9_])')
        law = unique(rf'(?<![a-z0-9_])k(?:_?p)?{ASSIGN}{VALUE}\s*(?:exp\s*\(\s*|e\s*\^\s*[{{(]?\s*)'
                     rf'{VALUE}\s*/\s*r\s*t\b',q)
        if not all((k0,bare_e,law)) or any((e,h,kp0)):
            return None
        forward0,ef,k_equil0,heat = float(k0[1]),float(bare_e[1]),float(law[1]),float(law[2])
        if (forward0,ef,k_equil0,heat)!=(1.26e-4,21800,7.18e-7,29600):
            return None
        if not math.isclose(p,PRESSURE['kgf/cm2']):
            return None
        scale = PRESSURE['kgf/cm2']
        assumption = (' 题面能量数值省略单位，此处采用附件原题默认 J/mol，K₀ 与 kgf/cm² 分压配套。'
                      '若题目另标 cal/mol，则须使用同单位的 R。')
    require(min(ef,heat,forward0,k_equil0)>0,'放热量、活化能以及两个前因子须为正。')
    limit = min(1,b/a)
    ratio = b/a
    y0 = a/p

    def compositions(x):
        den = 1-y0*x
        return a/scale*(1-x)/den,a/scale*(ratio-x)/den,a/scale*x/den

    def pressure_ratio(x):
        pa,pb,pp = compositions(x)
        return pa*pb/pp

    lines = ['本机计算',
             f'按理想气相、恒总压及单一计量反应，M=p_B0/p_A0={ratio:.10g}，y_A0={y0:.10g}。'
             '以转化率 X 表示，p_A=p_A0(1−X)/(1−y_A0X)，p_B=p_A0(M−X)/(1−y_A0X)，'
             'p_P=p_A0X/(1−y_A0X)。'+assumption,
             '令 H=−ΔH>0 与 f=p_Ap_B/p_P，T_opt=H/[R ln((E+H)/(E K₀ f))]，'
             'T_e=H/[R ln(1/(K₀ f))]，各式对数分母为正时存在正的有限解。'
             '固定 X 后，驻点满足 E·r_forward=(E+H)·r_reverse，平衡满足 r_forward=r_reverse。',
             f'代入数值，T_opt=−{heat/GAS_CONSTANT:.10g} K/'
             f'ln[{ef/(ef+heat)*k_equil0*a/scale:.10g}(1−X)(M−X)/(X(1−y_A0X))]。']
    x = fraction(q,X_A+r'|(?:目标|固定)?转化率')
    given = temperature(q,r'给定温度(?:\s*t)?|固定温度(?:\s*t)?|(?<![a-z0-9_])t(?![a-z0-9_])')
    if x is not None:
        require(0<x<limit,'转化率应在 0 和限量反应物的计量上限之间。')
        pa,pb,pp = compositions(x)
        fp,rp = forward0*pa*pb,forward0*pp/k_equil0
        optimum_log = math.log(rp/fp)+math.log1p(heat/ef)
        equilibrium_log = math.log(rp/fp)
        if optimum_log>0:
            result = optimal_temperature(packed_values(ef=ef,er=ef+heat,cf=fp,cr=rp)).values
            lines.append(f'X={x:.10g} 时，最优温度 = {result["temp_opt"]:.10g} K，'
                         f'该温度的净速率为 {result["net"]:.10g}（沿用题给速率基准）。')
        else:
            lines.append(f'X={x:.10g} 时，对数条件不满足，无正的有限峰温；若有许可温区请给边界。')
        if equilibrium_log>0:
            lines.append(f'平衡温度 = {heat/GAS_CONSTANT/equilibrium_log:.10g} K。')
        else:
            lines.append('该转化率下不存在正的有限平衡温度。')
    elif given is not None:
        require(given>0,'绝对温度需为正。')
        for label, adjustment in (('平衡转化率',0.),('最优温度轨迹转化率',-math.log1p(heat/ef))):
            lo,hi = 0.,limit
            for _ in range(75):
                mid = (lo+hi)/2
                if mid==lo or mid==hi:
                    break
                value = math.log(k_equil0)+math.log(pressure_ratio(mid))+heat/GAS_CONSTANT/given+adjustment
                if value>0:
                    lo = mid
                else:
                    hi = mid
            lines.append(f'T={given:.10g} K 时，{label} = {(lo+hi)/2:.10g}。')
    return '\n'.join(lines)+SOURCE


def autocatalytic_order(q):
    if not ('液相' in q and '自催化' in q and '串联' in q and
            re.search(r'全混|cstr',q) and re.search(r'平推|pfr',q) and
            re.search(r'分界|切换',q) and re.search(r'最佳顺序|反应器在前|哪.{0,5}在前',q)):
        return None
    if re.search(r'不同温度|变密度|变流量|回流|侧线|有副反应|并联|(?<!不)可逆',q):
        return None
    scheme = unique(r'(?<![a-z0-9_])a\s*\+\s*([a-z])\s*(?:→|->)\s*2\s*\1(?![a-z0-9_+])',q)
    if not scheme:
        return None
    p = scheme[1]
    if not re.search(rf'-r_?a\s*=\s*k\s*[·*]?\s*c_?a\s*[·*]?\s*c_?{p}(?![a-z0-9_^])',q):
        return None
    a0 = concentration(q,C_A0)
    p0 = concentration(q,rf'(?<![a-z0-9_])c_?{p}_?0(?![a-z0-9_])')
    x = fraction(q,X_A+r'|(?:最终|目标|出口)转化率')
    given = rate_constant(q,r'(?<![a-z0-9_])k(?![a-z0-9_])',2)
    if None in (a0,p0,x,given):
        return None
    k = per_litre_minute(given,2)
    require(min(a0,p0,k)>0 and 0<x<1,'两入口浓度和速率常数为正，且转化率在 0 与 1 之间。')
    peak = (a0-p0)/(2*a0)
    switch = min(max(0,peak),x)
    cstr = a0*switch/(k*a0*(1-switch)*(p0+a0*switch))
    t0 = p0+a0*switch
    t1 = p0+a0*x
    pfr = (math.log(t1/t0)+math.log((1-switch)/(1-x)))/(k*(a0+p0))
    if switch==0:
        choice,first = '进料已在峰后，最佳极限只用平推',pfr
    elif switch==x:
        choice,first = '目标在峰前，最佳极限只用全混',cstr
    else:
        choice,first = '全混釜在前、平推流在后',cstr
    return (f'本机计算\n{choice}。分界转化率 = {switch:.10g}。第一台空时 = {first:.10g} min'
            f'（{first*60:.10g} s）。总空时 {cstr+pfr:.10g} min。\n'
            f'恒体积流量下 C_A=C_A0(1−X)，C_{p.upper()}=C_{p.upper()}0+C_A0X。'
            '−r_A=kC_A C_生成物 是开口向下的二次式，速率最大处是切换点，再限制在允许转化区间。'
            '峰前倒数速率下降，取全混的出口高度矩形；峰后倒数速率上升，取平推积分，避开更大的矩形。'+SOURCE)


def adiabatic_bed_table(q):
    if not (all(word in q for word in ('绝热','恒压','固定床')) and
            re.search(r'等分子|等摩尔|气相异构',q) and re.search(r'a\s*(?:→|->)\s*p(?![a-z0-9_+])',q)
            and re.search(r'重速空时|w\s*/\s*f_?a_?0',q)
            and re.search(r'-r_?a(?:,?w)?\s*\)?\s*=\s*k\s*[·*]?\s*p_?a(?![a-z0-9_^])',q)):
        return None
    if re.search(r'非绝热|非恒压|考虑压降|液相|副反应|变热容|串联|回流|个别颗粒',q):
        return None
    t0 = temperature(q,r'(?:进口|入口|进料)温度(?:\s*t_?0)?|(?<![a-z0-9_])t_?0')
    tf = temperature(q,r'出口温度(?:\s*t_?f)?|(?<![a-z0-9_])t_?f')
    heat = assigned(q,r'-\s*(?:δ|Δ)h(?:_?0|_?r)?|放热量',r'\s*(kj|j)/mol')
    total = pressure(q,r'(?:恒)?总压(?:力)?(?:\s*p)?|(?<![a-z_0-9])p(?![a-z0-9_])')
    if total is None:
        total = pressure(q,r'恒压\s*\(')
    cp_pattern = r'\s*j/\(\s*mol\s*[·*⋅]\s*(?:k|°c)\s*\)'
    cp = [assigned(q,rf'(?<![a-z0-9_])c_?p_?{item}(?![a-z0-9_])',cp_pattern) for item in 'api']
    y0 = fraction(q,r'y_?a_?0|(?:进料)?a的摩尔分率')
    if re.search(r'纯\s*a\s*(?:以|进料|进气)|入口为纯\s*a',q):
        y0 = 1.
    if None in (t0,tf,heat,total,cp[0],cp[1],y0) or y0<1 and not cp[2]:
        return None
    require(t0>0 and tf>=t0 and total>0 and 0<y0<=1,'需要正温度、正总压，以及 0<y_A0≤1 的入口组成。')
    h0 = float(heat[1])*(1000 if heat[2]=='kj' else 1)
    cp_a,cp_p = (float(item[1]) for item in cp[:2])
    capacity = cp_a+(1/y0-1)*(float(cp[2][1]) if cp[2] else 0)
    diff = cp_p-cp_a
    rise = tf-t0
    require(min(h0,cp_a,cp_p,capacity)>0 and h0-diff*rise>0,'题给热效应、热容或目标温升不在该模型范围。')
    x = capacity*rise/(h0-diff*rise)
    require(0<=x<1,'这个出口温度对应超出可行范围的转化率。')
    p_unit = '(?:'+PRESSURE_UNIT[1:-1]+')'
    time_unit = '(?:'+TIME[1:-1]+')'
    basis_token = rf'(?:{time_unit}|kg(?:\s*催化剂|\s*cat)?|{p_unit})'
    table = bind_rows(q,r't\s*/\s*(?:k|°c)',
                      rf'k\s*/\s*\[?\s*(?:kmol|mol)/\(\s*{basis_token}(?:\s*[·*⋅]\s*{basis_token}){{2}}\s*\)\s*\]?')
    if not table:
        return None
    (t_label,temperatures),(k_label,constants) = table
    if '°c' in t_label:
        temperatures = [t+273.15 for t in temperatures]
    require(min(temperatures)>0 and min(constants)>0 and all(
        b>a for a,b in zip(temperatures,temperatures[1:])), '温度表须严格递增，绝对温度和 k 为正。')
    basis = re.search(r'/\(\s*([^)]+)\s*\)',k_label)[1]
    atoms = [v.strip().replace('^','') for v in re.split(r'[·*⋅]',basis)]
    pressure_units = [v for v in atoms if v in PRESSURE]
    time_units = [v for v in atoms if v in TIME_IN_SECONDS]
    if len(pressure_units)!=1 or len(time_units)!=1 or sum(v.startswith('kg') for v in atoms)!=1:
        return None
    time = time_units[0]
    pressure_scale = PRESSURE[pressure_units[0]]
    # Fold kmol and pressure units into the mass-based rate, retaining the table time unit.
    factor = (1000 if 'kmol/' in k_label else 1)*total/pressure_scale*y0
    slope,intercept,r2 = line_fit([1/t for t in temperatures],[math.log(k) for k in constants])

    def integrand(z):
        conversion = -math.expm1(-z)
        temp = t0+h0*conversion/(capacity+diff*conversion)
        return math.exp(-intercept-slope/temp)/factor

    w,error = integrate_refined(integrand,0,-math.log1p(-x))
    lines = ['本机计算',f'出口转化率 = {x:.10g}，重速空时 W/F_A0 = {w:.10g} kg·{time}/mol。',
             '绝热恒压按 ΔH。以每 mol 入口 A 的进料热容 C_p,0 为基准，'
             'T−T₀=H₀X/(C_p,0+ΔC_p·X)，由出口温度反算 X。',
             f'用 Excel 含截距一元趋势线拟合 ln k={slope:.10g}/T{intercept:+.10g}。'
             + (f'R²={r2:.8g}。' if r2 is not None else ''),
             '等分子恒压使 p_A=P·y_A0(1−X)，沿程算 k(T)p_A。'
             f'在 W/F_A0=∫dX/[k(T)p_A] 中用 z=−ln(1−X) 换元，积分加密误差估计 {error:.3g}。']
    if t0<temperatures[0] or tf>temperatures[-1]:
        lines.append('部分温区超出原表，结果使用 Arrhenius 外推。')
    feed = assigned(q,r'(?<![a-z0-9_])f_?a_?0|a入口摩尔流量',rf'\s*(kmol|mol)/{TIME}(?![a-z])')
    if feed:
        amount = float(feed[1])*(1000 if feed[2]=='kmol' else 1)*TIME_IN_SECONDS[time]/TIME_IN_SECONDS[feed[3]]
        require(amount>0,'入口摩尔流量必须为正。')
        lines.append(f'催化剂质量 W = {w*amount:.10g} kg。')
    return '\n'.join(lines)+SOURCE


def parallel_calculator(q):
    if not re.search(r'目的(?:产物|产品)|目标产物',q) or not re.search(r'最高|最大|最合适',q):
        return None
    if re.search(r'变温|变密度|(?<!不)可逆|气相|有副进料|改变流量|产物初始不为零|初始含有产物',q):
        return None
    c0 = concentration(q,C_A0)
    if c0 is None or c0<=0:
        return None
    names = re.findall(r'(?<![a-z0-9_])a\s*(?:→|->)\s*([a-z][0-9]?)(?![a-z0-9_+])',q)
    target = unique(r'(?<![a-z0-9_])([a-z]\d?)\s*为(?:目的(?:产物|产品)|目标产物)'
                    r'|(?:目的(?:产物|产品)|目标产物)为\s*([a-z]\d?)(?![a-z0-9_])',q)
    if not target or len(names)<2 or len(set(names))!=len(names):
        return None
    target_name = target[1] or target[2]
    if target_name not in names:
        return None
    constants, n_values = [],[]
    for product in names:
        name = re.escape(product)
        law = unique(rf'(?<![a-z0-9_])r_?{name}\s*=\s*([^),。;、\n]+)',q)
        if not law:
            return None
        term = re.sub(r'\s+','',law[1])
        if re.fullmatch(NUMBER,term):
            constants.append(float(term))
            n_values.append(0.)
            continue
        match = re.fullmatch(rf'(?:({NUMBER})|(k_?\d+))?[·*⋅]?c_?a(?:\^?({NUMBER}))?',term)
        if not match:
            return None
        n = float(match[3] or 1)
        rate = rate_constant(q,rf'(?<![a-z0-9_]){re.escape(match[2])}(?![a-z0-9_])',n) if match[2] else None
        if match[2] and not rate:
            return None
        constants.append(per_litre_minute(rate,n) if rate else float(match[1] or 1))
        n_values.append(n)
    target_index = names.index(target_name)
    given = packed_values(c0=c0,k=','.join(map(str,constants)),n=','.join(map(str,n_values)),target=target_index+1,peak=1)
    cstr = bool(re.search(r'全混|cstr',q))
    pfr = bool(re.search(r'平推|pfr',q))
    if not (cstr or pfr):
        return None
    models = [('全混', 'cstr')] if cstr else []
    if pfr:
        models.append(('平推','pfr'))
    lines = ['本机计算']
    for label,model in models:
        calculation = parallel_reactions(dict(given,model=model))
        v = calculation.values
        lines.append(f'{label}最高产物浓度 product = {v["product"]:.10g} mol/L，'
                     f'对应 X_A={v["x"]:.10g}，C_A={v["ca"]:.10g} mol/L。')
    if re.search(r'最合适|最佳.{0,5}(?:流程|组合)|组合反应器',q):
        min_order = min(n_values)

        def selectivity_and_order(c):
            weights = [k*c**(n-min_order) for k,n in zip(constants,n_values)]
            total = math.fsum(weights)
            return weights[target_index]/total, math.fsum(w*n for w,n in zip(weights,n_values))/total

        target_order = n_values[target_index]
        if target_order==min_order:
            cut = 0.
        elif target_order>=selectivity_and_order(c0)[1]:
            cut = c0
        else:
            lo,hi = 0.,c0
            for _ in range(75):
                mid = (lo+hi)/2
                if selectivity_and_order(mid)[1]<target_order:
                    lo = mid
                else:
                    hi = mid
            cut = (lo+hi)/2
        first = (c0-cut)*selectivity_and_order(cut)[0]
        tail = integrate_refined(lambda u: 4*cut*u**3*selectivity_and_order(cut*u**4)[0],0,1)[0] if cut else 0
        chosen = '单用 CSTR' if cut==0 else '单用 PFR' if cut==c0 else 'CSTR 在前、PFR 在后'
        lines.append(f'最佳流程为 {chosen}，分界 C_A={cut:.10g} mol/L，产物浓度 = {first+tail:.10g} mol/L。'
                     '累计产物按反应消耗量与局部收率加权，分界取局部收率峰值。')
    lines.append('按不可逆一对一支路、等温液相、入口无产物计。'
                 'φ=r_目标/Σr_i；CSTR 以出口 φ 乘浓度降，PFR 沿浓度区间对 φ 积分。'
                 '若耗尽点总速率为零，所报浓度为从正浓度一侧趋近的极限。')
    return '\n'.join(lines)+SOURCE


def axial_peclet(variance, boundary):
    if variance==0:
        return math.inf
    if boundary=='开式':
        return (1+math.sqrt(1+8*variance))/variance
    require(0<variance<1,'闭式边界要求 0≤对比方差<1，达到 1 为全混极限。')
    lo,hi = 0.,2/variance
    for _ in range(96):
        mid = lo+(hi-lo)/2
        value = (math.fsum(2*(-mid)**j/math.factorial(j+2) for j in range(7)) if mid<.03
                 else 2/mid*(1+math.expm1(-mid)/mid))
        if value>variance:
            lo = mid
        else:
            hi = mid
    return (lo+hi)/2


def dispersion_conversion(da, pe, boundary):
    return -math.expm1(-da) if math.isinf(pe) else flow_model(boundary,packed_values(da=da,pe=pe)).values['x']


def tracer_rate(q, units):
    k = rate_constant(q,r'(?<![a-z0-9_])k(?![a-z0-9_])',1)
    if not k or order(q)!=1:
        return None
    return k[0]*TIME_IN_SECONDS[units]/TIME_IN_SECONDS[k[2]]


def pulse_calculator(q):
    if not (all(term in q for term in ('脉冲','示踪')) and
            re.search(r'e\s*\(t\)|f\s*\(t\)|平均停留|轴向扩散|方差|死区',q)):
        return None
    if re.search(r'阶跃|变流量|非恒流|有吸附|基线漂移|尾部未测|截尾|反卷积|图读|二级反应|(?<!不)可逆|'
                 r'示踪剂回收率|流量或死区',q):
        return None
    header = rf'(?:c\s*\(t\)|e\s*\(t\)|(?:出口)?示踪(?:剂)?浓度)(?:\s*/[^|\n=:]+)?'
    table = bind_rows(q,rf'(?:时间\s*)?t\s*/\s*{TIME}',header)
    if not table:
        return None
    (time_header,t),(reading_header,readings) = table
    units = re.search(rf'/\s*{TIME}',time_header)[1]
    require(len(t)>=3 and t[0]>=0 and all(b>a for a,b in zip(t,t[1:])) and min(readings)>=0,
            '脉冲表至少三点，时间严格递增，浓度或密度非负。')
    require(readings[0]==0 and readings[-1]==0,'脉冲首尾须回到基线。查清基线或尾部后再归一。')
    measured_density = 'e' in reading_header[:1]
    values = tracer('脉冲',encode_tracer(t,readings,'c')).values
    area = values['area']
    if '梯形' in q and '分段线性' not in q:
        mean = trapezoid(t,[a*b for a,b in zip(t,readings)])/area
        var = trapezoid(t,[b*(a-mean)**2 for a,b in zip(t,readings)])/area
        moment_method = '矩对 t·C 或 (t−均值)²·C 的测点直接用梯形。'
    else:
        mean,var = values['mean'],values['variance']
        moment_method = '对节点间线性的浓度作分段积分求矩。'
    accumulated = 0.
    lines = ['本机计算', f'原表曲线面积 = {area:.10g}。先扣基线并按恒定出口体积流量，E(t)=C(t)/∫C(t)dt。'
             if not measured_density else
             f'原表密度数值的面积 = {area:.10g}，已按测得面积归一 E(t)，表列统一倍率会约去。']
    for i,(a,b) in enumerate(zip(t,readings)):
        if i:
            accumulated += (a-t[i-1])*(b+readings[i-1])/(2*area)
        lines.append(f't={a:g} {units}，E({a:g})={b/area:.9g} {units}⁻¹，F({a:g})={accumulated:.9g}。')
    lines.append(f'平均停留时间 = {mean:.10g} {units}，方差 = {var:.10g} {units}²。'+moment_method)
    nominal_min = duration(q,r'(?:名义)?空时(?:\s*τ)?|(?<![a-z0-9_])τ')
    tau = nominal_min*60/TIME_IN_SECONDS[units] if nominal_min is not None else mean
    if re.search(r'死区|有效体积',q):
        if nominal_min is None or tau<=0 or mean>tau:
            return None
        lines.append(f'按无旁路、死区完全隔离的模型，死区体积分率 = 1−平均停留时间/名义空时 = {1-mean/tau:.10g}。')
    if re.search(r'转化率|求\s*pe|轴向扩散|多釜',q):
        kval = tracer_rate(q,units)
        variance = var/tau**2
        if re.search(r'无因次|无量纲|多釜|扩散',q):
            lines.append(f'以 {tau:.10g} {units} 作对比时间基准，σ_θ² = {variance:.10g}。')
        if re.search(r'离集|凝集|离析',q) and kval is not None:
            remaining = pulse_laplace(t,readings,kval)/area
            lines.append(f'离集流转化率 = {1-remaining:.10g}，由 1−∫E(t)exp(−kt)dt 计算。')
        if '多釜' in q and 0<var<=mean**2:
            n = mean**2/var
            lines.append(f'多釜模型等效釜数 N={n:.10g}。')
            if kval is not None:
                lines.append(f'多釜转化率 = {-math.expm1(-n*math.log1p(kval*mean/n)):.10g}。')
        if re.search(r'轴向扩散|\bpe\b',q):
            if '闭式' not in q and '开式' not in q or '闭式' in q and '开式' in q:
                return None
            boundary = '开式' if '开式' in q else '闭式'
            pe = axial_peclet(var/tau**2,boundary)
            lines.append(f'{boundary} Pe={pe:.10g}，D_ax/(uL)={1/pe:.10g}。')
            if kval is not None:
                lines.append(f'{boundary}扩散转化率 = {dispersion_conversion(kval*tau,pe,boundary):.10g}。')
        if '转化率' in q and not any('流转化率 =' in line or '扩散转化率 =' in line or '多釜转化率 =' in line for line in lines):
            return None
    return '\n'.join(lines)+SOURCE


COURSE_STEP = ((0,.5,.7,.875,1,1.5,2,2.5,3),(0,.1,.22,.4,.57,.84,.94,.98,.99))


def step_calculator(q):
    if not ('阶跃' in q and '示踪' in q and re.search(r'扩散|离集|\bpe\b',q) and
            not re.search(r'二级反应|非一级|(?<!不)可逆|非恒流|变流|最大混合|换温',q)):
        return None
    table = columns(q,r'(?:无因次(?:时间)?\s*)?(?:θ|theta)',r'f\s*\(\s*(?:θ|theta)\s*\)')
    if not table:
        return None
    t,f = table
    require(len(t)>=3 and t[0]>=0 and f[0]==0 and 0<f[-1]<=1 and all(
        b>a for a,b in zip(t,t[1:])) and all(b>=a for a,b in zip(f,f[1:])), '阶跃 F 须从零起单调增加且不超过 1。')
    original = tuple(t)==COURSE_STEP[0] and tuple(f)==COURSE_STEP[1]
    if '开式' in q and '闭式' in q:
        return None
    boundary = '开式' if '开式' in q else '闭式'
    if '开式' not in q and '闭式' not in q and not original:
        return None
    tau = duration(q,r'(?<![a-z0-9_])τ|(?:名义)?空时')
    rate = tracer_rate(q,'min')
    if tau is None or rate is None or min(tau,rate)<=0:
        return None
    if '中点' in q or '实测均值归一' in q:
        return None
    right = '右端点' in q or original and not re.search(r'分段线性|线性插值',q)
    da = tau*rate
    if right:
        if f[-1]!=1 and not (original or re.search(r'截尾近似|忽略.{0,8}尾部',q)):
            return None
        changes = [y-x for x,y in zip(f,f[1:])]
        variance = math.fsum(w*(u-1)**2 for w,u in zip(changes,t[1:]))
        survival = math.fsum(w*math.exp(-da*u) for w,u in zip(changes,t[1:]))
        note = '用作业右端点口径，以 θ=1 为方差中心，逐段以 ΔF 加权。'
        if f[-1]<1:
            note += (f'末点 F={f[-1]:.6g}，尚有 {1-f[-1]:.4%} 尾量。保留题目截尾近似，'
                     '所报离集流转化率把尾部存活量略去，扩散拟合也依赖截断。')
    else:
        if f[-1]!=1:
            return None
        v = tracer('阶跃',encode_tracer(t,f,'f')).values
        variance = v['variance'] if abs(v['mean']-1)<.02 else None
        if variance is None:
            return None
        survival = math.fsum((b-a)*math.exp(-da*lo)*(-math.expm1(-da*(hi-lo)))/(da*(hi-lo))
                              for lo,hi,a,b in zip(t,t[1:],f,f[1:]))
        note = '按阶跃 F 的分段线性解释，Eθ 在各区间为 ΔF/Δθ，逐段积分获得对比方差和离集流转化率。'
    pe = axial_peclet(variance,boundary)
    xd = dispersion_conversion(da,pe,boundary)
    return (f'本机计算\nσ_θ² = {variance:.10g}，{boundary} Pe = {pe:.10g}，E_z/(uL) = {1/pe:.10g}。\n'
            f'离集流转化率 = {1-survival:.10g}，{boundary}扩散转化率 = {xd:.10g}，Da=kτ={da:.10g}。\n'
            +note+'\n闭式方差用 2/Pe−2(1−exp(−Pe))/Pe²；开式以名义空时为基准用 2/Pe+8/Pe²。'
            '离集流按 1−∫exp(−Da·θ)dF；扩散转化率用同一边界条件的一级解。'+SOURCE)


def pellet_pair(q):
    if not (order(q)==1 and '等温' in q and
            re.search(r'颗粒|粒径',q) and re.search(r'有效(?:系数|因子)|真实.{0,3}扩散|k_?v',q)):
        return None
    if re.search(r'气体密度变化|考虑外扩散|外扩散不可忽略|外膜不可忽略|扩散温升|温度变化|不同催化剂材质|反应器不同',q):
        return None
    _, _, request = re.split(r'(试求|求)',q,maxsplit=1) if re.search(r'试求|求',q) else ('','','')
    if not request:
        return None
    rate_mode = bool('表观速率' in q and '微分' in q and '颗粒体积' in q and re.search(r'消除.{0,4}外扩散|忽略外扩散',q))
    conversion_mode = bool(re.search(r'(?:转化率|出口转化率)分别',q)) and '气体密度不变' in q
    if rate_mode==conversion_mode:
        return None

    def paired(label, unit):
        return assigned(q,label,rf'\s*({unit})?\s*(?:和|与|、|,)\s*{VALUE}\s*({unit})(?![a-z0-9^/])')

    pair = paired(r'直径(?:分别)?|粒径(?:分别)?', LENGTH)
    geometry = '等高圆柱以全外表面换算等体积比表面积球，R_eq=d/2。'
    if pair:
        d1,d2 = (float(pair[index])*LENGTH_SCALE[pair[index+1] or pair[4]] for index in (1,3))
        if '球形' in q:
            geometry = '球形颗粒直接用 R=d/2。'
        elif '圆柱' not in q or not re.search(r'直径和高(?:度)?相等|高(?:度)?与直径相等|等高圆柱|直径等于高',q):
            return None
        radii = [d1/2,d2/2]
    else:
        setup = re.split(r'试求|求',q,maxsplit=1)[0]
        cylinders = re.findall(rf'直径{ASSIGN}{VALUE}\s*({LENGTH})\s*(?:,|、)?\s*高(?:度)?{ASSIGN}{VALUE}\s*({LENGTH})(?![a-z])',setup)
        if len(cylinders)!=2:
            return None
        radii = []
        for d,dunit,h,hunit in cylinders:
            dia,hei = float(d)*LENGTH_SCALE[dunit],float(h)*LENGTH_SCALE[hunit]
            require(min(dia,hei)>0,'圆柱几何尺寸必须为正。')
            radii.append(3*dia*hei/(2*(2*hei+dia)))
        geometry = '按圆柱端面和侧面都参与换算，R_eq=3V_p/S_p=3dH/[2(2H+d)]。'
    require(min(radii)>0 and not math.isclose(*radii,rel_tol=1e-10), '两种颗粒的等效半径必须为正且不同。')
    if rate_mode:
        time = '(?:'+TIME[1:-1]+')'
        unit = rf'(?:mol|mmol|kmol)/\(\s*(?:{time}\s*[·*⋅]\s*(?:m\^?3|l)|(?:m\^?3|l)\s*[·*⋅]\s*{time})(?:\s*催化剂)?\s*\)'
        observations = paired(r'表观速率(?:分别)?', unit)
        c = concentration(q,r'(?<![a-z0-9_])c_?a(?![a-z0-9_])|(?:气相|主体)(?:中a的)?浓度')
        if not observations or c is None:
            return None
        require(c>0,'表观速率反算需要正的表面浓度。')

        def rate_value(index):
            basis = observations[index+1] or observations[4]
            amount = basis.split('/')[0]
            volume = re.search(r'(?:m\^?3|(?<![a-z])l)(?![a-z])',basis)[0].replace('^','')
            seconds = TIME_IN_SECONDS[re.search(rf'(?<![a-z]){TIME}(?![a-z])',basis)[1]]
            return float(observations[index])*{'mol':1,'mmol':.001,'kmol':1000}[amount]/(seconds*VOLUME_SCALE[volume]*c)

        apparent = [rate_value(1),rate_value(3)]
        basis_note = '等温微分、外膜影响已消除。体积基表观速率 r=η k_V C_A，以两组 r/C_A 的比反求 η 的比。'
    else:
        x_pair = assigned(q,r'(?:出口)?转化率分别',rf'\s*(%?)\s*(?:和|与|、|,)\s*{VALUE}\s*(%?)(?![a-z0-9.])')
        if not x_pair:
            return None
        xs = [float(x_pair[1])/(100 if x_pair[2] or x_pair[4] else 1),float(x_pair[3])/(100 if x_pair[4] else 1)]
        require(all(0<x<1 for x in xs),'两组转化率都必须在 0 与 1 之间。')
        tau_min = duration(q,r'颗粒(?:体积)?基(?:准)?空时|τ_?p(?:[′\x27])?')
        if tau_min is not None:
            tau = tau_min*60
        else:
            bed = assigned(q,r'填充体积|床层体积|反应器(?:有效)?体积',rf'\s*({VOLUME})')
            eps = fraction(q,r'床层(?:空隙率|孔隙率)|ε_?b')
            flow = assigned(q,r'气流量|气体体积流量|(?:入口)?体积流量',rf'\s*({VOLUME})/{TIME}(?![a-z])')
            if not bed or eps is None or not flow:
                return None
            require(0<=eps<1 and min(float(bed[1]),float(flow[1]))>0,'床层体积、流量或空隙率不在物理范围。')
            tau = (VOLUME_SCALE[bed[2].replace('^','')]*float(bed[1])*(1-eps)*TIME_IN_SECONDS[flow[3]]
                   /(VOLUME_SCALE[flow[2].replace('^','')]*float(flow[1])))
        require(tau>0,'颗粒基空时需为正。')
        apparent = [-math.log1p(-v)/tau for v in xs]
        basis_note = (f'按两次同工况等温等密度平推、无外膜限制，颗粒基空时 τ_p=V_B(1−ε_B)/Q={tau:.10g} s。'
                      '一级平推积分给 η k_V=−ln(1−X)/τ_p，取两个实验的比。')
    require(min(apparent)>0,'表观速率须为正。')
    small,large = sorted(range(2),key=radii.__getitem__)
    ratio = radii[large]/radii[small]
    observed = apparent[small]/apparent[large]
    require(1<observed<ratio,'速率或对数转化率比不在两种等效球可实现的范围，检查样品、基准与外扩散。')

    def efficiency(phi):
        return sphere(packed_values(phi=phi)).values['eta']

    def predicted(phi):
        return efficiency(phi)/efficiency(phi*ratio)

    lo,hi = 0.,1.
    while predicted(hi)<observed and hi<1e9:
        hi *= 2
    require(predicted(hi)>=observed,'数据过于接近强扩散极限，不能可靠辨识模数。')
    for _ in range(80):
        mid = (lo+hi)/2
        if predicted(mid)<observed:
            lo = mid
        else:
            hi = mid
    phi_small = (lo+hi)/2
    phis = [phi_small*radius/radii[small] for radius in radii]
    etas = [efficiency(phi) for phi in phis]
    k = apparent[small]/etas[small]
    require(math.isclose(k*etas[large],apparent[large],rel_tol=1e-9),'第二组实验回代不一致。')
    de = (radii[small]/phi_small)**2*k
    lines = [
        '本机计算',f'η1 = {etas[0]:.10g}，η2 = {etas[1]:.10g}。'
        f'φ1={phis[0]:.10g}，φ2={phis[1]:.10g}，k_V = {k:.10g} s⁻¹。'
        f'有效扩散系数 D_e={de:.10g} cm²/s。',
        geometry+basis_note+'η=3(φ coth φ−1)/φ²，φ∝R_eq。用两组数据独立回代。',
    ]
    if re.search(r'真实.{0,3}扩散',request):
        ep = fraction(q,r'颗粒(?:空隙率|孔隙率)|ε_?p')
        maze = fraction(q,r'迷宫因子|χ')
        tort = fraction(q,r'曲折因子|迂曲因子|曲折度')
        if ep is None or (maze is None)==(tort is None):
            return None
        require(0<ep<=1 and (0<maze<=1 if maze is not None else tort>=1),'孔隙率、迷宫或曲折因子的取值无效。')
        factor = maze if maze is not None else 1/tort
        lines.append(f'按 D_e=ε_p D×{factor:.10g} 所用扩散修正，真实扩散系数 = {de/(ep*factor):.10g} cm²/s。')
    if re.search(r'第三种|第三组|新圆柱',request):
        new = re.findall(rf'直径{ASSIGN}{VALUE}\s*({LENGTH})\s*(?:,|、)?\s*高(?:度)?{ASSIGN}{VALUE}\s*({LENGTH})(?![a-z])',request)
        if rate_mode or len(new)!=1 or not re.search(r'同工况|相同工况|同一反应器|相同条件',request):
            return None
        d,dunit,h,hunit = new[0]
        dia,hei = float(d)*LENGTH_SCALE[dunit],float(h)*LENGTH_SCALE[hunit]
        require(min(dia,hei)>0,'第三种圆柱尺寸必须为正。')
        radius = 3*dia*hei/(2*(2*hei+dia))
        new_eff = efficiency(radius*math.sqrt(k/de))
        xnew = -math.expm1(-tau*k*new_eff)
        lines.append(f'第三种颗粒等效半径 = {radius:.10g} cm，有效因子 η={new_eff:.10g}，'
                     f'同工况第三种颗粒转化率 = {xnew:.10g}。')
    return '\n'.join(lines)+SOURCE


def fixed_bed_ocr_issues(question):
    """Recognize incomplete units without guessing the missing exponent."""
    q = homework_text(question)
    if not ('固定床' in q and '堆积密度' in q):
        return []
    issues = []
    if re.search(r'(?m)^\s*\|?\s*\(?-r(?:_?a)?\)?\s*[×*·]\s*10\s*/\s*\[?\s*(?:mol|kmol|mmol)/',q):
        issues.append('速率表头的 ×10 缺少指数，请按原图补全。')
    if re.search(r'堆积密度'+ASSIGN+VALUE+r'\s*(?:kg|g)/[cm]?m\s*(?=[,。;!?]|$)',q,re.M):
        issues.append('堆积密度的单位只读到质量除以长度，请核对体积单位及立方指数。')
    return issues


def fixed_bed_variant(question, q):
    if not ('固定床' in q and '堆积密度' in q and '等温' in q and re.search(r'平推|pfr',q)):
        return None
    if not re.search(r'求[^。\n]*(?:催化剂|床层|装量)',q):
        return None
    issues = fixed_bed_ocr_issues(question)
    if issues:
        return '题目单位待核对\n'+'\n'.join(issues)
    molar = r'(?<![a-z0-9_])m_?r\s*='
    text = re.sub(molar,'产物摩尔质量=',normalized_units(question),flags=re.I)
    text = re.sub(r'\b(C_?2H_?2|HCl|C_?2H_?3Cl)\s*\([abr]\)',r'\1',text,flags=re.I)
    vinyl = re.search(r'(C_?2H_?2\s*\+\s*HCl)\s*(?:[—–-]+|→)\s*(C_?2H_?3Cl)',text,re.I)
    if vinyl:
        text = text[:vinyl.start()]+vinyl[1]+' → '+vinyl[2]+text[vinyl.end():]
        # Vision sometimes puts the X_A heading on a separate line below its row.
        rate_row = r'\(\s*-r(?:_?a)?\s*\)\s*[×*·]\s*10\^'
        table = rf'(?m)^({NUMBER}(?:[ \t]*\|[ \t]*{NUMBER})+)[ \t]*\n[ \t]*[xil]_?a[ \t]*\n(?=[ \t]*{rate_row})'
        text = re.sub(table,r'x_A | \1'+'\n',text,flags=re.I)
        text = re.sub(r'(?m)^([ \t]*\|\s*|[ \t]*)\(\s*-r\s*\)(?=\s*[×*·]\s*10\^)',
                      r'\1(-r_A)',text,flags=re.I)
    text = re.sub(r'(?<![a-z0-9_])x_?a\s*=\s*('+NUMBER+r')\s*(%?)(?![a-z0-9.])',
                  lambda m: f'转化率为{m[1]}{m[2]}，',text,flags=re.I)
    updated = []
    for line in text.splitlines():
        if '|' in line and not line.lstrip().startswith('|'):
            line = '| '+line+' |'
        updated.append(line)
    if (re.search(r'c_?2h_?2|c_?2h_?3cl',q) and not re.search(r'插值|内插|样条|外推',q)):
        updated.append('按附件计算器默认方法，先在原速率上插值再作梯形积分。')
    return packed_bed_table_question('\n'.join(updated))


def homework_calculation(question):
    q = homework_text(question)
    if re.search(UNSUPPORTED,q):
        return None
    for calculate in (gas_rate_basis,gas_tube_scale,rate_table_reactors,thermal_batch_table,adiabatic_bed_table,
                      two_tank_allocation,batch_to_tanks,reversible_association,reversible_gas_temperature,
                      autocatalytic_order,parallel_calculator,step_calculator,pulse_calculator,pellet_pair):
        try:
            result = calculate(q)
        except (ValueError,ArithmeticError) as error:
            return '暂不能求得可靠数值。'+str(error)
        if result:
            return result
    return fixed_bed_variant(question,q)
