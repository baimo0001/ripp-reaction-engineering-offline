"""Solve coupled balances only where the question specifies the model and units."""

import math
import re

from 进阶校核 import GAS_CONSTANT
from 数值工具 import NUMBER, normalize_numeric_text
from 吸附面积 import bet_surface_answer
from 作业变式 import homework_calculation


ASSIGN = r'\s*(?:[=:]|为|等于)?\s*'
NUM = '('+NUMBER+r')(?![.\d])'
INV_TIME = r'\s*(?:min\s*\^?\s*-1|/min)'


def scalar(q, labels, units=''):
    values = re.findall(r'(?:'+labels+')'+ASSIGN+NUM+units,q)
    if len(values)!=1:
        raise ValueError('a unique value with the stated basis is required')
    value = float(values[0])
    if not math.isfinite(value):
        raise ValueError('input is not finite')
    return value


def stages_with_bypass(q):
    if not (all(word in q for word in ('理想气体','旁路','鲜料','惰性','全混','平推'))
            and re.search(r'等温等压|恒温恒压|同温同压',q)
            and re.search(r'(?:各组分|组成).{0,14}(?:旁路|相同|比例)|同组成(?:的)?旁路',q)
            and re.search(r'最后.{0,14}(?:混合|合流)|出口混合',q)
            and re.search(r'-r_?a\s*=\s*k_?p\s*[·*]?\s*p_?a\b',q)
            and re.search(r'求.{0,120}(?:容积|体积)',q)):
        return None
    if re.search(r'非等温|非等压|压降|副反应|多段|并联反应器|回流|循环|补料|选择性|初始产物不为零'
                 r'|绘图|绘制|优化旁路|反求旁路',q):
        return None
    schemes = re.findall(r'(?<![a-z\d._+])(\d*)\s*a\s*(?:→|->)\s*(\d*)\s*p(?![a-z\d_+]|\s*\+)',q)
    orders = re.findall(r'(?:通过|经过|依次通过|先经|先经过)\s*(?:稳态)?(全混(?:流)?釜|平推(?:流)?管)'
                        r'[^。]{0,12}?(?:再|接|和|及)\s*(?:进入|通过|经|进)?\s*(?:稳态)?(全混(?:流)?釜|平推(?:流)?管)',q)
    if len(schemes)!=1 or len(orders)!=1:
        return None
    rate_unit = r'\s*mol\s*/\s*\(\s*l\s*[·*]\s*min\s*[·*]\s*kpa\s*\)'
    flow_unit = r'\s*mol\s*/\s*min\b'
    k = scalar(q,r'(?<![a-z0-9_])k_?p(?![a-z0-9_])',rate_unit)
    pressure = scalar(q,r'总压|(?<!分)压力',r'\s*kpa\b')
    b = scalar(q,r'(?:各组分的|有|比例为)\s*(?='+NUMBER+r'\s*%[^。]{0,10}旁路)',r'\s*%')/100
    same_feed = re.search(r'鲜料\s*a\s*(?:与|和)惰性(?:气)?\s*各',q)
    if same_feed:
        fa = fi = scalar(q,r'惰性(?:气)?\s*各',flow_unit)
    else:
        fa = scalar(q,r'鲜料.{0,8}?\ba',flow_unit)
        fi = scalar(q,r'惰性(?:气体|气)?',flow_unit)
    kind = {orders[0][0][0:2],orders[0][1][0:2]}
    if kind!={'全混','平推'} or not (min(k,pressure,fa)>0 and fi>=0 and 0<=b<1):
        return None
    a, product = (int(raw or '1') for raw in schemes[0])
    if min(a,product)<=0:
        return None
    y0 = fa/(fa+fi)
    eps = y0*(product/a-1)
    p0 = pressure*y0
    fa_branch = (1-b)*fa
    mixed_measure = r'混合出口(?:实测)?\s*a\s*摩尔分(?:率|数)'
    target_conversion = r'(?:最终)?混合(?:后的目标|出口要求相对鲜料\s*a\s*的?|出口目标)\s*转化率'
    if re.search(mixed_measure+ASSIGN+NUM,q):
        y_given = scalar(q,mixed_measure,r'(?!\s*%)')
        if not 0<y_given<y0 or re.search(target_conversion+ASSIGN+NUM,q):
            return None
        ratio = y_given/y0
        target = (1-ratio)/(1+eps*ratio)
        external = f'由 y_A/y_A0=(1−X)/(1+εX) 和实测 y_A={y_given:.8g} 反算整体 X={target:.8g}。'
    else:
        target = scalar(q,target_conversion,r'(?!\s*%)')
        external = ''
    if not 0<target<1-b:
        return None
    xend = target/(1-b)
    first_mixed = orders[0][0].startswith('全混')
    first = r'全混(?:釜|流釜)' if first_mixed else r'平推(?:管|流管)'

    def p_a(x):
        return p0*(1-x)/(1+eps*x)

    p_measured = re.search(first+r'出口(?:实测)?\s*a\s*分压',q)
    if p_measured:
        ratio = scalar(q,first+r'出口(?:实测)?\s*a\s*分压',r'\s*kpa\b')/p0
        if not 0<ratio<=1:
            return None
        x1 = (1-ratio)/(1+eps*ratio)
        middle = f'由 p_A/p_A0=(1−X)/(1+εX) 反算首级 X₁={x1:.8g}。'
    else:
        x1 = scalar(q,first+r'出口(?:累计)?转化率',r'(?!\s*%)')
        if not re.search(r'(?:以|按)(?:反应)?支路入口\s*a\s*为基准',q):
            return None
        middle = f'首级累计转化率 X₁={x1:.8g}，基准是反应支路入口。'
    if not (0<=x1<=xend<1 and 1+eps*xend>0):
        return None
    xm0,xm1 = (0.,x1) if first_mixed else (x1,xend)
    xp0,xp1 = (x1,xend) if first_mixed else (0.,x1)
    vc = fa_branch*(xm1-xm0)/(k*p_a(xm1))
    integral = (1+eps)*math.log1p((xp1-xp0)/(1-xp1))-eps*(xp1-xp0)
    vp = fa_branch*integral/(k*p0)
    mixed_a = fa*(1-target)
    mixed_total = (fa+fi)*(1+eps*target)
    y = mixed_a/mixed_total
    total_change = (1-b)*(fa+fi)*eps*(xp1-xp0)
    state = '上升' if total_change>0 else '下降' if total_change<0 else '相等'
    return (
        f'结论\n首级 X₁={x1:.8g}，反应支路末端 X₂={xend:.8g}，混合出口 y_A={y:.8g}。'
        f'全混釜 V={vc:.8g} L，平推管 V={vp:.8g} L。'
        f'平推管入口和出口 p_A 分别为 {p_a(xp0):.8g}、{p_a(xp1):.8g} kPa。\n'
        '推导\n'
        f'旁路继承鲜料组成，支路 F_A0={fa_branch:.8g} mol/min。{external}'
        f'外部 X=(1−b)X₂={target:.8g}，不能让旁路物料进入反应器衡算。'
        f'取鲜料 y_A0={y0:.8g}，计量给 ε=y_A0({product}/{a}−1)={eps:.8g}。'
        f'局部总量比 F_T/F_T0=1+εX，p_A=p_A0(1−X)/(1+εX)，p_A0={p0:.8g} kPa。'
        f'{middle}\n'
        f'全混釜取出口分压 {p_a(xm1):.8g} kPa，用 F_A0(X_out−X_in)=V_C k_p p_A,out。'
        f'平推管从 X={xp0:.8g} 到 {xp1:.8g}，沿程积分 '
        'V_P=F_A0/(k_p p_A0)∫(1+εX)/(1−X)dX，'
        '原函数为 −(1+ε)ln(1−X)−εX。\n'
        f'复核\n混合出口 F_A={mixed_a:.8g} mol/min，F_T={mixed_total:.8g} mol/min，两者相除得到摩尔分率。'
        f'平推管内总流量变化 {total_change:.8g} mol/min，故其进出口总流量{state}。'
        '\n依据 [R-GAS]、[V3.1-22]；使用两级反应器和外部混合的物料守恒。'
    )


def cooled_bed(q):
    if not (all(word in q for word in ('稳态','恒密度','固定床','平推','催化剂','外膜','有效因子','本征一级','移热'))
            and re.search(r'参数.{0,10}恒定|温区.{0,10}近似恒定',q)
            and re.search(r'不可逆单反应|单一不可逆',q)
            and re.search(r'最高温度|温度最大|热点',q)
            and re.search(r'恒定移热强度',q)):
        return None
    if re.search(r'可逆副反应|非恒密度|变密度|压降不可|温度相关|换热介质温度|轴向扩散不可'
                 r'|绘制|另求压降|最优进料',q):
        return None
    mass_rate = r'\s*l\s*/\s*\(\s*kgcat\s*[·*]\s*s\s*\)'
    km = scalar(q,r'本征一级(?:速率)?常数',mass_rate)
    phi = scalar(q,r'内扩散有效因子')
    kf = scalar(q,r'外膜质量基准系数',mass_rate)
    inlet_pair = r'入口\s*a'+ASSIGN+NUMBER+r'\s*mol/s[,、]\s*'
    c0 = scalar(q,r'(?:进料|入口)?\s*a\s*(?:的)?浓度|'+inlet_pair,r'\s*mol/l\b')
    velocity_basis = re.search(r'进料(?:体积)?流量',q)
    if velocity_basis:
        fa = c0*scalar(q,r'进料(?:体积)?流量',r'\s*l/s\b')
    else:
        fa = scalar(q,r'入口\s*a\s*(?:摩尔流量)?',r'\s*mol/s\b')
    temp0 = scalar(q,r'入口(?:温度)?|温度',r'\s*k\b')
    hr = scalar(q,r'反应放热',r'\s*kj/mol\s*a\b')
    cp = scalar(q,r'(?:流股)?总热容流率',r'\s*kj/\(s[·*]k\)')
    removal = scalar(q,r'恒定移热强度',r'\s*kj/\(kgcat[·*]s\)')
    target = scalar(q,r'(?:设计|目标)出口\s*x_?a',r'(?!\s*%)')
    if not (min(km,kf,fa,c0,temp0,hr,cp)>0 and removal>=0 and 0<phi<=1 and 0<target<1):
        return None
    effective = phi*km
    overall = 1/(1/kf+1/effective)
    lam = overall*c0/fa
    theta, beta = hr*fa/cp,removal/cp
    w = -math.log1p(-target)/lam

    def temperature(weight):
        return temp0+theta*(-math.expm1(-lam*weight))-beta*weight

    end = temperature(w)
    candidates = [(0.,temp0),(w,end)]
    if 0<beta<theta*lam:
        middle = math.log(theta*lam/beta)/lam
        if 0<middle<w:
            candidates.append((middle,temperature(middle)))
    w_max,t_max = max(candidates,key=lambda pair:pair[1])
    if end<=0 or not all(math.isfinite(v) for v in (w,w_max,t_max)):
        return None
    location = '入口' if w_max==0 else '出口' if w_max==w else '床层内点'
    size = ''
    if '床层体积' in q:
        density = scalar(q,r'床层堆积密度',r'\s*kgcat/m\^?3')
        if density<=0:
            return None
        size = f'床层体积 W/ρ_b={w/density:.8g} m³。'
    alternative = ''
    factor = re.findall(r'外膜系数(?:提高到|改为|增为|变为)(?:原先的|原来的|原值的)?\s*'+NUM+r'\s*倍',q)
    if re.search(r'(?:漏掉|忽略)外膜阻力',q):
        alt_k = effective
        alternative = '去掉外膜阻力'
    elif len(factor)==1 or re.search(r'外膜系数(?:提高一倍|加倍|提升一倍)',q):
        multiple = float(factor[0]) if factor else 2.
        if multiple<=1:
            return None
        alt_k = 1/(1/(multiple*kf)+1/effective)
        alternative = f'外膜系数变为原值的 {multiple:.8g} 倍'
    elif re.search(r'(?:只把|改变|增大|提高)外膜(?:系数|传质)',q):
        return None
    if alternative:
        alt_w = -math.log1p(-target)/(alt_k*c0/fa)
        alt_end = temp0+theta*target-beta*alt_w
        alternative = (f'\n{alternative}时，总系数为 {alt_k:.8g} L/(kgcat·s)，'
                       f'所需 W={alt_w:.8g} kgcat，低于原设计。达到同一 X 的总反应放热相同。'
                       + (f'单位质量移热强度为正，减少 W 会减少累计移热，出口升至 {alt_end:.8g} K。'
                          if beta>0 else '没有外部移热，达到相同转化率的出口温度相同。'))
    return (
        f'结论\n催化剂质量 W={w:.8g} kgcat。{size}出口 T={end:.8g} K，'
        f'最高温度 {t_max:.8g} K 位于{location} W={w_max:.8g} kgcat，'
        f'对应 X={-math.expm1(-lam*w_max):.8g}。\n'
        '推导\n令颗粒表面无积累，同一催化剂质量基准上 '
        f'k_f(C_b−C_s)=ηk_m C_s，ηk_m={effective:.8g} L/(kgcat·s)，'
        f'C_s/C_b={kf/(kf+effective):.8g}，总系数 k=(1/k_f+1/(ηk_m))⁻¹={overall:.8g} L/(kgcat·s)。\n'
        f'F_A0={fa:.8g} mol/s，恒密度平推床按 dX/dW=k C_A0(1−X)/F_A0={lam:.8g}(1−X)，'
        '故 X=1−exp(−λW)，由目标反求 W。'
        f'热量衡算为 T=T₀+θX−βW={temp0:.8g}+{theta:.8g}X−{beta:.8g}W，'
        'θ=(−ΔH)F_A0/Ċ_p，β=q′/Ċ_p。'
        f'dT/dW=θλ exp(−λW)−β，入口斜率 {theta*lam-beta:.8g}、'
        f'出口斜率 {theta*lam*(1-target)-beta:.8g} K/kgcat；比较两端和床长内的导数零点。'
        f'{alternative}\n复核\n两种阻力总系数小于任一单项系数；'
        f'尾端 X=1−exp(−λW)={target:.8g}，热量闭合。依据 [R-DIFFUSION]、[R-EXAM-FLUX-TOPIC]。'
    )


def stoichiometric_tank_fit(q):
    if not (all(term in q for term in ('稳态','恒密度','等温','液相','全混','组分生成速率','空时','出口'))
            and re.search(r'入口只有\s*[a-z]\b',q) and re.search(r'求.{0,90}k_?1.{0,8}k_?2',q)):
        return None
    if re.search(r'非等温|逆反应|多釜|副反应|回流|拟合误差|多组数据',q):
        return None
    side = r'\d*\s*[a-z](?:\s*\+\s*\d*\s*[a-z])*'
    steps = re.findall(r'(?<![a-z0-9_+])('+side+r')\s*(?:→|->)\s*('+side+r')(?![a-z\d_+]|\s*\+)',q)
    fits = re.findall(r'\br_([a-z])'+ASSIGN+r'([0-9.]*)\s*[·*]?\s*k_?([12])\s*'
                      r'((?:c_[a-z](?:\^?\d+)?\s*[·*]?\s*)+)',q)
    if len(steps)!=2 or len(fits)!=2 or {entry[2] for entry in fits}!={'1','2'}:
        return None
    species = sorted(set(re.findall(r'[a-z]',''.join(''.join(step) for step in steps))))
    stoich = []
    for reactants,products in steps:
        vector = dict.fromkeys(species,0)
        for sign,side_terms in ((-1,reactants),(1,products)):
            for coefficient,name in re.findall(r'(\d*)\s*([a-z])',side_terms):
                vector[name] += sign*int(coefficient or '1')
        stoich.append(vector)

    inflow = re.search(r'入口只有\s*([a-z])\b',q)[1]
    c_unit = r'\s*kmol/m\^?3'
    if inflow not in species:
        return None
    c0 = scalar(q,r'\bc_'+inflow+r'0',c_unit)
    tau = scalar(q,r'空时',r'\s*s\b')
    outflow = re.findall(r'\bc_([a-z])'+ASSIGN+NUM+c_unit,q)
    if len(outflow)!=2 or len({name for name,_ in outflow})!=2 or c0<=0 or tau<=0:
        return None
    (m1,c1),(m2,c2) = outflow
    if m1 not in species or m2 not in species:
        return None
    rhs = [float(c)-(c0 if name==inflow else 0.) for name,c in outflow]
    v1,v2 = stoich
    det = v1[m1]*v2[m2]-v2[m1]*v1[m2]
    if det==0:
        return None
    z = ((rhs[0]*v2[m2]-v2[m1]*rhs[1])/det,(v1[m1]*rhs[1]-rhs[0]*v1[m2])/det)
    outlet = {name:(c0 if name==inflow else 0.)+v1[name]*z[0]+v2[name]*z[1] for name in species}
    if min(z)<=0 or min(outlet.values())<-1e-9*c0:
        return None
    values = []
    for r, factor, step, law in fits:
        i = int(step)-1
        power_terms = re.findall(r'c_([a-z])\^?(\d*)',law)
        factor = float(factor or '1')
        if r not in species or stoich[i][r]<=0 or stoich[1-i][r]!=0 or factor<=0:
            return None
        if not power_terms or any(name not in outlet or outlet[name]<=0 for name,_ in power_terms):
            return None
        orders = [(name,int(power or '1')) for name,power in power_terms]
        power = sum(n for _,n in orders)
        k = outlet[r]/(tau*factor*math.prod(outlet[name]**n for name,n in orders))
        units = 's⁻¹' if power==1 else 'm³/(kmol·s)' if power==2 else f'(m³/kmol)^{power-1}/s'
        factors = ''.join('C_'+name.upper()+(f'^{n}' if n!=1 else '') for name,n in orders)
        values.append((i,f'k_{i+1}=C_{r.upper()},out/[τ·{factor:g}·{factors}]={k:.8g} {units}'))
    balances = []
    for r in species:
        signed = f'{v1[r]:+d}ξ₁{v2[r]:+d}ξ₂'
        balances.append(f'C_{r.upper()},out=C_{r.upper()},in{signed}')
    concentration_text = '，'.join(f'C_{name.upper()}={val:.8g}' for name,val in outlet.items())
    factors_text = '，'.join(line for _,line in sorted(values))
    return (
        f'结论\n出口浓度 {concentration_text}，统一为 kmol/m³。{factors_text}。\n'
        '推导\n以单位入口体积为基准，ξ_i=τr_i,extent。稳态取出口组成，'
        + '；'.join(balances)+f'。由两项实测出口浓度联立解 ξ₁={z[0]:.8g}、ξ₂={z[1]:.8g} kmol/m³。'
        '组分净生成率等于各步进度速率乘该步有符号计量数的和。'
        f'在本题两个速率标记组分各只在一步生成，逐项用稳态积累为零换回 k，{factors_text}。\n'
        '复核\n用各步正进度回算给定的出口浓度。依据 [V3.1-22] 和组分计量。'
    )


def reversible_liquid_temperature(q):
    if not (all(word in q for word in ('固定组成','恒密度','液相','可逆一级','arrhenius'))
            and re.search(r'a\s*(?:⇌|↔|<=>|⇄)\s*p\b',q)
            and re.search(r'最佳温度|净消耗.{0,8}更快|速率最大点',q)):
        return None
    if re.search(r'气相|非恒密度|复杂反应|反应级数变化|副反应|最佳体积',q):
        return None
    a = scalar(q,r'\bc_?a',r'\s*mol/l\b')
    product = scalar(q,r'\bc_?p',r'\s*mol/l\b')
    ref = scalar(q,r'\bt_?ref',r'\s*k\b')
    paired_rates = re.findall(r'正[、]?逆速率常数分别(?:为|是)\s*'+NUM+INV_TIME+
                              r'\s*(?:和|与|、)\s*'+NUM+INV_TIME,q)
    if len(paired_rates)==1:
        kf,kr = map(float,paired_rates[0])
    else:
        kf,kr = (scalar(q,r'\bk_?'+label,INV_TIME) for label in ('f','r'))
    energy = r'\s*kj/mol\b'
    paired_energies = re.findall(r'正[、]?逆活化能分别(?:为|是)\s*'+NUM+r'\s*(?:kj/mol)?\s*'
                                 r'(?:和|与|、)\s*'+NUM+energy,q)
    if len(paired_energies)==1:
        ef,er = (1000*float(s) for s in paired_energies[0])
    else:
        ef,er = (1000*scalar(q,r'\be_?'+label,energy) for label in ('f','r'))
    if not (min(kf,kr,a,product,ref,ef)>0 and er>ef):
        return None
    interval = re.findall(r'允许\s*'+NUM+r'\s*k?\s*≤\s*t\s*≤\s*'+NUM+r'\s*k\b',q)
    discrete = re.findall(r'(?:锁定|设定|选择)\s*'+NUM+r'\s*k\s*(?:或|和)\s*'+NUM+r'\s*k\b',q)
    if len(interval)+len(discrete)!=1:
        return None
    low,high = map(float,(interval or discrete)[0])
    if not 0<low<high:
        return None

    def rates(t):
        u = (1/ref-1/t)/GAS_CONSTANT
        return kf*math.exp(ef*u),kr*math.exp(er*u)

    def net(t):
        forward,reverse = rates(t)
        return forward*a-reverse*product

    def cross(log_target_ratio):
        base = math.log(kf*a)-math.log(kr*product)
        reciprocal = 1/ref+GAS_CONSTANT/(er-ef)*(log_target_ratio-base)
        return 1/reciprocal if reciprocal>0 else None

    endpoints = (low,high)
    if discrete:
        peak = None
        explanation = '仅比较两个设定点。换组成时 C_A 和 C_P 改变，须在各自条件下重算净速率再选择。'
    else:
        peak = cross(math.log(er/ef))
        eq = cross(0)
        peak_text = f'无约束最佳温度 {peak:.8g} K' if peak else '没有有限正温度的内点最大值'
        eq_text = f'固定组成平衡温度 {eq:.8g} K' if eq else '没有有限正的平衡温度'
        explanation = (f'{peak_text}，{eq_text}。候选点取可行温区的两端和其中的驻点。'
                       '正、逆速率比随温度严格降低，内点驻点由增转减。')
    choices = (*endpoints,peak) if peak is not None and low<peak<high else endpoints
    best = max(choices,key=net)
    comparisons = []
    for t in endpoints:
        left,right = rates(t)
        rate = net(t)
        direction = '净正向' if rate>0 else '净逆向' if rate<0 else '平衡'
        comparisons.append(f'{t:.8g} K 平衡组成比 C_P/C_A={left/right:.8g}，净速率 {rate:.8g} mol/(L·min)，{direction}')
    return (
        f'结论\n允许工况下 {best:.8g} K 净消耗速率最大，为 {net(best):.8g} mol/(L·min)。'
        f'{explanation}\n推导\n由 k_i(T)=k_i,ref exp[(E_i/R)(1/T_ref−1/T)]，令 '
        'r_f=k_f C_A、r_r=k_r C_P。净速率 r=r_f−r_r。'
        '固定组成的导数 dr/dT=(E_f r_f−E_r r_r)/(RT²)，驻点满足 r_f/r_r=E_r/E_f。'
        '组成固定的平衡满足 r_f=r_r。在给定 T 求平衡组成比时，该比为 k_f/k_r，'
        '实际 C_P/C_A 低于平衡比即为净正向。\n复核\n'
        +'。'.join(comparisons)+'。依据 [V5.1-17]。'
    )


def film_limited_absorber(q):
    if not (all(word in q for word in ('填料塔','逆流','稀释','瞬时不可逆','忽略气液总体流量变化',
                                        '最小','填料高度','c_b,crit','气膜','反应面'))
            and re.search(r'计量\s*1\s*:\s*1',q)
            and re.search(r'a\s*\+\s*b\s*(?:→|->)',q)):
        return None
    if re.search(r'反应可逆|液相供料分段|多反应|变化总压|富集有机相',q):
        return None
    cb = scalar(q,r'入口液\s*b\b',r'\s*mol/l\b')
    ct = scalar(q,r'液体总摩尔浓度',r'\s*mol/l\b')
    flow = scalar(q,r'总气摩尔通量(?:\s*g\b)?',r'\s*mol/\(cm\^?2[·*]s\)')
    pressure = scalar(q,r'总压',r'\s*kpa\b')
    kg = scalar(q,r'\bk_?ga',r'\s*mol/\(cm\^?3[·*]kpa[·*]s\)')
    kl = scalar(q,r'\bk_?la',r'\s*s\^?-1\b')
    diffusivity = scalar(q,r'\bd_?a\s*/\s*d_?b')
    ratio = scalar(q,r'(?:实际(?:取)?\s*)?\bl\s*/\s*g\b')
    comp = re.findall(r'气相\s*a\s*摩尔分数从\s*'+NUM+r'\s*(?:降到|降至)\s*'+NUM,q)
    if len(comp)!=1:
        return None
    yin,yout = map(float,comp[0])
    if not (0<yout<yin<1 and 0<cb<ct and min(flow,pressure,kg,kl,diffusivity,ratio)>0):
        return None
    molar_spend = ct*(yin-yout)
    minimum = molar_spend/cb
    if ratio<minimum:
        return (f'实际 L/G={ratio:.8g} 低于计量最低值 {minimum:.8g}，'
                '连总量衡算都不能满足，达不到指定出口气体组成。依据 1∶1 液相计量。')
    outlet = max(0.,cb-molar_spend/ratio)
    critical = diffusivity*(kg/kl)*(pressure*yin)*1000
    if outlet<critical:
        design = '液体出口供 B 小于门槛，不能按全塔气膜控制计算填料高度。需要液膜条件和可能的切换位置。'
    else:
        height = flow*math.log(yin/yout)/(kg*pressure)
        design = (f'最少的液相 B 位于气体入口，那里又是临界值最大的截面。'
                  f'该截面已满足，沿塔可取 p_Ai≈0。定 G、P，用 G dy/dz=−k_Ga P y，'
                  f'Z=G/(k_GaP)·ln(y_in/y_out)={height:.8g} cm={height/100:.8g} m。')
    return (
        f'结论\n理论最小 L/G={minimum:.8g}，实际出口 B 为 {outlet:.8g} mol/L。{design}\n'
        '推导\n按 1 mol 总气计吸收 A=y_in−y_out，正好等于耗 B 的摩尔数。'
        '液相同一基准可供 (L/G)(C_B,in−C_B,out)/C_T；令 C_B,out=0 得理论下限。'
        f'气体入口 p_A={pressure*yin:.8g} kPa，反应面门槛 '
        f'(D_A/D_B)(k_Ga/k_La)p_A×1000={critical:.8g} mol/L，乘 1000 将 mol/cm³ 换为 mol/L。\n'
        '复核\n在理论最小 L/G 时液体出口 B 为零，气体入口分压仍为正，'
        '气膜控制假设在端部失效，该高度式不能用于最低流量。依据 [R-FILMRESISTANCE] 和逆流柱物料衡算。'
    )


def pressure_activation(q):
    if not (all(word in q for word in ('理想气体','相同','分压','浓度','表观活化能'))
            and re.search(r'p_?a\s*=\s*c_?a\s*r\s*t',q)
            and re.search(r'(?:固定|恒定).{0,18}(?:分压系数|分压系数.{0,4}恒定)|分压系数确实恒定',q)):
        return None
    law = re.findall(r'-r_?a\s*=\s*'+NUM+r'\s*p_?a\s*\^?(\d+)',q)
    temperatures = re.findall(r'在\s*'+NUM+r'\s*k\s*(?:和|与|及)\s*'+NUM+r'\s*k',q)
    if len(law)!=1 or len(temperatures)!=1:
        return None
    prefactor,order = map(float,law[0])
    t1,t2 = map(float,temperatures[0])
    if min(prefactor,t1,t2)>0 and order>0 and t1!=t2:
        value = order*GAS_CONSTANT*math.log(t2/t1)/(1/t1-1/t2)
    else:
        return None
    selected = re.findall(r'浓度基准下\s*'+NUM+r'\s*k\s*(?:的)?局部',q)
    local = ''
    if selected:
        t = float(selected[0])
        if len(selected)!=1 or not min(t1,t2)<=t<=max(t1,t2):
            return None
        local = f'在 {t:.8g} K 为 {order*GAS_CONSTANT*t/1000:.8g} kJ/mol。'
    return (
        f'结论\n固定 A 分压的两点表观活化能为 0。固定 A 浓度的两点表观活化能为 {value/1000:.8g} kJ/mol。\n'
        f'推导\n令 n={order:g}。p_A=C_A RT，故浓度幂律 k_C(T)={prefactor:g}(RT)^{order:g}。'
        '两点 Arrhenius 斜率给 E_C=R ln[k_C(T₂)/k_C(T₁)]/(1/T₁−1/T₂)。'
        f'局部斜率按 −R dln k_C/d(1/T)=nRT，{local}\n'
        '复核\n局部斜率随 T 改变。两点只给区间表观量，浓度基准的温度依赖是 T 的幂律。'
        '依据 [V2.1-05] 与理想气体状态式。'
    )


def bubble_bed_inventory(q):
    if not (all(term in q for term in ('鼓泡流化床','静床','堆积密度','催化剂','一阶气泡'))
            and re.search(r'd\(1-x_?a\)/dl_?f\s*=\s*-\(k_?b/u_?b\)\(1-x_?a\)',q)
            and re.search(r'床层入口\s*x_?a\s*=\s*0\b',q)
            and re.search(r'求.{0,80}(?:静床高|装填量)',q)):
        return None
    if re.search(r'气泡直径沿床变化|旁路|非一阶|固体夹带|换操作条件|气泡分配变化',q):
        return None
    velocity = scalar(q,r'\bu_?b',r'\s*m/s\b')
    k = scalar(q,r'\bk_?b',r'\s*s\^?-1\b')
    expansion = scalar(q,r'运行床高与相同截面静床高比')
    area = scalar(q,r'床截面积',r'\s*m\^?2\b')
    density = scalar(q,r'催化剂静床堆积密度',r'\s*kg/m\^?3\b')
    original = scalar(q,r'现有静床高',r'\s*m\b')
    x = scalar(q,r'目标\s*x_?a',r'(?!\s*%)')
    if not (min(velocity,k,area,density,original)>0 and expansion>=1 and 0<x<1):
        return None
    height = -velocity/k*math.log1p(-x)
    settled = height/expansion
    mass = settled*area*density
    return (
        f'结论\n运行床高 L_f={height:.8g} m，静床高 L₀={settled:.8g} m，'
        f'催化剂总质量 W={mass:.8g} kg。相对现有装填量变化 {(settled/original-1):.6%}。\n'
        '推导\n按题给气泡相一阶模型和入口边界积分得 ln(1−X_A)=−(K_b/u_b)L_f。'
        'L₀ 等于运行床高除以膨胀高度比，质量按静床体积乘静床堆积密度。'
        f'同截面、同堆密下现有 W₀={original*area*density:.8g} kg，相对变化为 W/W₀−1。\n'
        '复核\n按运行床高回代给定 X_A。依据题给模型及 [V9.2-08] 的床层基准。'
    )


def course_calculation(question):
    q = normalize_numeric_text(question)
    for method in (bet_surface_answer,stages_with_bypass,cooled_bed,stoichiometric_tank_fit,reversible_liquid_temperature,
                   film_limited_absorber,pressure_activation,bubble_bed_inventory):
        try:
            result = method(q)
        except (ValueError,ArithmeticError):
            continue
        if result:
            return result
    return homework_calculation(question)
