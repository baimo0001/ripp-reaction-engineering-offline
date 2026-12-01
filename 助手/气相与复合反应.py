"""Isothermal gas reactors and simple parallel or consecutive reactions."""
import math
import re
import unicodedata
from collections import Counter

from 确定性求解 import Solution, fields, gas, gas_feed, number, require, stoichiometry
from 数值工具 import NUMBER, TIME, TIME_IN_SECONDS, normalize_numeric_text


ARROW = r'(?:→|->)'
CLAUSE_END = r'(?=\s*(?:[,;。；、!?]|$))'
PERCENT = r'\s*(%?)(?=\s*(?:[,;。；、!?]|的(?:位置|工况|状态)|时|$))'


ELEMENTARY_ARROW = r'⇌|↔|⇄|<=>|<->|→|->'
ELEMENTARY_TERM = r'(?:[1-9]\d*\s*)?[A-Z]'
ELEMENTARY_SIDE = ELEMENTARY_TERM + r'(?:\s*\+\s*'+ELEMENTARY_TERM+r')*'


def elementary_steps_evidence(question):
    """Apply mass action and signed stoichiometry to explicit elementary steps."""
    q = unicodedata.normalize('NFKC',question)
    if not ('均相' in q and '基元' in q and re.search(r'速率|耗率',q)):
        return None
    if re.search(r'非基元|非均相|气固|气液|固液|总包(?:反应|步骤)|总反应|表面|吸附|分压|'
                 r'\d+\s*/\s*\d+\s*[A-Z]|\d+\.\d+\s*[A-Z]',q):
        return None
    scheme = re.compile(r'(?<![a-zA-Z\d_+./])('+ELEMENTARY_SIDE+r')\s*('+ELEMENTARY_ARROW+r')'
                        r'\s*('+ELEMENTARY_SIDE+r')(?![a-zA-Z\d_./]|\s*\+)')
    steps = scheme.findall(q)
    if len(steps) < 2 or len(steps) != len(re.findall(ELEMENTARY_ARROW,q)):
        return None

    def coefficients(side):
        count = Counter()
        for amount,species in re.findall(r'(?:(\d+)\s*)?([A-Z])',side):
            count[species] += int(amount or '1')
        return count

    def product(side):
        return ' '.join(f'C_{species}' + (f'^{power}' if power != 1 else '')
                        for species,power in sorted(side.items()))

    rates, balances = [], {}
    for step,(left,arrow,right) in enumerate(steps,1):
        reactants, products = coefficients(left), coefficients(right)
        rate = f'v_{step}=k_f,{step} {product(reactants)}'
        if arrow not in ('→','->'):
            rate += f'−k_r,{step} {product(products)}'
        rates.append(rate)
        for species in reactants.keys() | products.keys():
            terms = balances.setdefault(species,[])
            coefficient = products[species]-reactants[species]
            if coefficient:
                sign = '−' if coefficient<0 else '+' if terms else ''
                multiplier = str(abs(coefficient)) if abs(coefficient)>1 else ''
                terms.append(f'{sign}{multiplier}v_{step}')

    net = '、'.join(f'r_{species}={"".join(terms) or "0"}' for species,terms in sorted(balances.items()))
    return ('按题面顺序编号，k_f,i 和 k_r,i 分别表示第 i 步正、逆速率常数，请对应题设符号。'
            '用浓度基准，正逆单向速率按各自反应物的计量数取幂。'
            + '、'.join(rates) + '。各物种按产物减反应物计量数乘对应净速率并求和，' + net + '。'
            '可任选一步核对系数，质量守恒用分子质量加权。')


def slow_surface_adsorption_evidence(question):
    """Eliminate singly occupied coverages from a specified slow adsorption step."""
    q = normalize_numeric_text(question)
    if not (all(term in q for term in ('表面反应','快平衡','位点','净速率'))
            and re.search(r'各占(?:一个|1个)位点|每种[^。;]{0,20}占一个位点',q)):
        return None
    if re.search(r'解离吸附|多位点|位点不均匀|不同类型位点|平行反应|副反应|另有慢步|并非[^。;]{0,8}快平衡',q):
        return None

    reversible = r'\s*(?:⇌|↔|⇄|<=>|<->)\s*'
    adsorption = re.findall(r'(?<![a-z\d_])([a-z])\s*\(g\)\s*\+\s*\*'+reversible+
                            r'\1\*\s*(?:是|为)\s*唯一(?:的)?慢(?:吸附)?步',q)
    site = r'([a-z])\s*\*'
    pairing = re.findall(r'表面反应\s*'+site+r'\s*\+\s*'+site+reversible+site+r'\s*\+\s*'+site+
                         r'(?![a-z\d_*]|\s*\+)',q)
    theta = r'θ_?([a-z])'
    equilibrium = re.findall(r'(?<![a-z\d_])(k_?[1-9]\d*)\s*=\s*'+theta+r'\s*[·*]?\s*'+theta+
                             r'\s*/\s*\(\s*'+theta+r'\s*[·*]?\s*'+theta+r'\s*\)'+CLAUSE_END,q)
    equilibrated = re.findall(r'(?<![a-z_])([a-z](?:\s*[、,及与和]\s*[a-z]){2})\s*(?:由|服从)\s*'
                              r'θ_?i\s*=\s*k_?i\s*[·*]?\s*p_?i\s*[·*]?\s*θ_?\*(?![a-z_*])',q)
    if any(len(items)!=1 for items in (adsorption,pairing,equilibrium,equilibrated)):
        return None
    slow = adsorption[0]
    left_a,left_b,right_a,right_b = pairing[0]
    if len({left_a,left_b,right_a,right_b})!=4 or slow not in (left_a,left_b):
        return None
    partner = left_b if left_a==slow else left_a
    if set(re.findall(r'[a-z]',equilibrated[0]))!={partner,right_a,right_b}:
        return None
    if not re.search(r'(?<![a-z\d_])p_?'+partner+r'\s*>\s*0'+CLAUSE_END,q):
        return None
    if not re.search(r'(?<![a-z\d_])k_?a\s*[·*]?\s*p_?'+slow+r'\s*[·*]?\s*θ_?\*\s*-\s*k_?d\s*[·*]?\s*θ_?'+slow+CLAUSE_END,q):
        return None
    constant,top_a,top_b,bottom_a,bottom_b = equilibrium[0]
    numerator,denominator = {top_a,top_b},{bottom_a,bottom_b}
    left,right = {left_a,left_b},{right_a,right_b}
    if (numerator,denominator) not in ((left,right),(right,left)):
        return None

    k_surface = 'K_'+constant.lstrip('k_')
    slow,partner,right_a,right_b = (item.upper() for item in (slow,partner,right_a,right_b))
    products = f'K_{right_a} K_{right_b} p_{right_a} p_{right_b}'
    partner_weight = f'K_{partner} p_{partner}'
    ratio = (f'{k_surface} {products}/({partner_weight})' if numerator==left
             else f'{products}/({k_surface} {partner_weight})')
    fast_sum = ' + '.join(f'K_{species} p_{species}' for species in (partner,right_a,right_b))
    all_coverages = '+'.join('θ_'+species for species in (slow,partner,right_a,right_b))
    return (f'按题给的快平衡常数方向，解出慢吸附物的覆盖度权重 q={ratio}，'
            f'所以 θ_{slow}=qθ_*。这一步除以共反应物的覆盖度，保留 p_{partner}；'
            f'题设 p_{partner}>0，且吸附常数为正。快平衡的另外三个权重分别为 {fast_sum.replace(" + ","、")}。'
            f'位点守恒 θ_*+{all_coverages}=1，故 θ_*=1/(1+q+{fast_sum})。'
            f'代入慢步净速率 k_a p_{slow} θ_*−k_d θ_{slow}，得 r=(k_a p_{slow}−k_d q)/(1+q+{fast_sum})。'
            f'分母为正，r=0 当且仅当 k_a p_{slow}=k_d q。回代时用同一快平衡常数方向，'
            '由位点总和为一及两单向项相等复核。')


def dissociative_site_order_evidence(question):
    """Use independent first-site competition and second-site dissociative adsorption."""
    q = normalize_numeric_text(question)
    if not (all(word in q for word in ('独立','第一类位点','第二类位点','快速分子吸附','解离吸附','竞争','慢步'))
            and re.search(r'忽略其他覆盖|只有(?:上述|所列)覆盖',q)
            and re.search(r'p_?b[^。;]{0,8}(?:加倍|翻倍)',q)):
        return None
    if re.search(r'不独立|非独立|相互转移|另有慢步|副反应|逆反应|多层吸附|非快速',q):
        return None
    if not (re.search(r'\bb_?2\s*\+\s*2\s*\*_?2\s*(?:⇌|↔|⇄|<=>|<->)\s*2\s*b\s*\*_?2(?![\d_])',q)
            and re.search(r'\br\s*=\s*k\s*[×·*]?\s*θ_?a\s*[×·*]?\s*θ_?b\b',q)
            and re.search(r'\bk_?b\s*=\s*θ_?b\s*\^?2\s*/\s*\(\s*p_?b\s*θ_?\*?_?2\s*\^?2\s*\)',q)):
        return None
    value = r'('+NUMBER+r')\s*'
    constants = [
        re.findall(r'\bk_?'+label+prefix+value+r'(mpa|kpa|pa)\s*\^?-1(?!\d)',q)
        for label,prefix in (('a',r'\s*=\s*'),('p',r'\s*=\s*'),('b',r'\s*=\s*[^。;]+?=\s*'))
    ]
    if any(len(match)!=1 for match in constants):
        return None
    pressures = re.findall(r'\bp_?a\s*=\s*'+value+r'[,、]\s*p_?b\s*=\s*'+value
                           +r'[,、]\s*p_?p\s*=\s*'+value+r'(mpa|kpa|pa)\b',q)
    if len(pressures)!=1:
        return None
    scale = {'mpa':1e6, 'kpa':1000, 'pa':1}
    try:
        input_pressures = [number(p)*scale[pressures[0][-1]] for p in pressures[0][:3]]
        ads = [number(match[0][0])/scale[match[0][1]] for match in constants]
        if min(input_pressures[:2])<=0 or input_pressures[2]<0 or min(ads)<=0:
            return None
        a,b,p = [k*pressure for k,pressure in zip((ads[0],ads[2],ads[1]),input_pressures)]
        b = math.sqrt(b)
        if min(a,b)<=0 or not all(map(math.isfinite,(a,b,p,1+a+p))):
            return None
        theta_a, theta_b = a/(1+a+p), b/(1+b)
        n_a = (1+p)/(1+a+p)
        n_b = .5/(1+b)
        speedup = 1+(math.sqrt(2)-1)/(1+math.sqrt(2)*b)
    except (ValueError, ArithmeticError):
        return None
    return ('第一类 θ_*1+θ_A+θ_P=1，第二类 θ_*2+θ_B=1。'
            '令 a=K_Ap_A、p=K_Pp_P、b=√(K_Bp_B)。'
            '快平衡给 θ_A=a/(1+a+p)、θ_B=b/(1+b)。'
            f'r/k=ab/[(1+a+p)(1+b)]={theta_a*theta_b:.10g}。'
            f'只变各自分压时 n_A=1−θ_A={n_a:.10g}，n_B=(1−θ_B)/2={n_b:.10g}。'
            f'B 压力加倍时 b 乘 √2，实际速率比 √2(1+b)/(1+√2 b)={speedup:.10g}。'
            '第二类位点覆盖度随分压变化，局部级数也随之变化，跨有限压力区间用原速率式。')


def adsorption_temperature_order_evidence(question):
    """Differentiate the given single-adsorbate coverage law at fixed pressure or temperature."""
    q = unicodedata.normalize('NFKC',question).replace('−','-')
    if not ('级数' in q and '表观活化能' in q and re.search(r'(?:固定|恒定)\s*p_?[Aa]',q)):
        return None
    if re.search(r'分压也变|温压联动|非等温床|热质传递|内扩散|外扩散|解离吸附|竞争吸附',q):
        return None

    value = r'('+NUMBER.replace('e[','[eE][')+r')'
    b = r'K\s*[·×*]?\s*p_?[Aa]\b'
    exponent = r'(?:\s*\^\s*'+value+r')?'
    weight = r'(?:'+b+r'|\(\s*'+b+r'\s*\))'
    law = re.findall(r'\br\s*=\s*k\s*[·×*]?\s*'+weight+exponent+r'\s*/\s*'
                     r'\(\s*1\s*\+\s*'+b+r'\s*\)'+exponent+CLAUSE_END,q)
    if len(law)!=1:
        return None
    rt = r'(?:\(\s*R\s*T\s*\)|R\s*T)'
    if not (re.search(r'\bk\s*=\s*A\s*[·×*]?\s*exp\s*\(\s*-\s*E_?s\s*/\s*'+rt+r'\s*\)'+CLAUSE_END,q)
            and re.search(r'\bK\s*=\s*K_?0\s*[·×*]?\s*exp\s*\(\s*\+?\s*Q\s*/\s*'+rt+r'\s*\)'+CLAUSE_END,q)):
        return None

    per_mole = r'\s*([kK]?[jJ])\s*/\s*mol'
    intrinsic = re.findall(r'\bE_?s\s*=\s*'+value+per_mole+CLAUSE_END,q)
    adsorption = re.findall(r'\bQ\s*=\s*'+value+per_mole+CLAUSE_END,q)
    conditions = re.findall(r'\b'+b+r'\s*=\s*'+value+r'\s*(?:和|与|、|及)\s*'+value
                            +r'\s*(?:两|两个|这两个)?\s*(?:工况|状态|条件)',q)
    if any(len(items)!=1 for items in (intrinsic,adsorption,conditions)):
        return None
    try:
        m,h = [number(power or '1') for power in law[0]]
        first,second = [number(item) for item in conditions[0]]
        es,heat = [number(items[0][0])/(1000 if items[0][1].lower()=='j' else 1)
                   for items in (intrinsic,adsorption)]
    except ValueError:
        return None
    if min(first,second)<=0 or min(m,h)<0:
        return None

    results = []
    for weight in (first,second):
        order = (m-h)+h/(1+weight)
        eapp = es-heat*order
        if not all(map(math.isfinite,(order,eapp))):
            return None
        results.append(f'b={weight:.10g} 时 θ={weight/(1+weight):.10g}，n_A={order:.10g}，'
                       f'E_app={eapp:.10g} kJ/mol。')
    return (f'令 b=Kp_A、θ=b/(1+b)，按题式取 m={m:.10g}、h={h:.10g}。'
            'ln r=ln k+m ln b−h ln(1+b)。固定温度时 ∂ln b/∂ln p_A=1，'
            '故 n_A=m−hθ。固定 p_A，令 z=1/T，有 dln k/dz=−E_s/R、dln b/dz=Q/R，'
            '故 E_app=E_s−Qn_A=E_s−Q(m−hθ)。'
            + ''.join(results) +
            '当 h>0，覆盖度上升使 m−hθ 减小。若 Q>0，升温使吸附减弱，'
            'Qn_A 表示吸附对本征温度响应的修正。'
            '当 Qn_A>E_s 时 E_app 为负，等号给零，小于时为正。'
            '若 m=h，饱和极限 n_A→0、E_app→E_s，可用来复核。')


def pfr_pressure_scaling_evidence(question):
    """Keep fixed molar and fixed volumetric inlet conditions on their own bases."""
    q = normalize_numeric_text(question)
    if not (all(word in q for word in ('理想气体','惰性','总压','入口组成固定','转化率','体积之比'))
            and re.search(r'平推流|\bpfr\b',q) and re.search(r'等温|恒温',q)
            and re.search(r'(?:总)?入口摩尔流量(?:固定|不变)',q)
            and re.search(r'(?:总)?入口体积流量(?:固定|不变)',q)
            and re.search(r'沿程总压(?:恒定|不变)|恒压',q)):
        return None
    if re.search(r'非理想|非等温|压降|可逆|副反应|活度|逸度|体积流量随温度变化|压强改变动力学',q):
        return None
    equation = re.findall(r'(?<![a-z0-9_+.])([\d.]*)\s*a\s*(?:→|->)\s*([\d.]*)\s*([a-z])(?![a-z0-9_+]|\s*\+)',q)
    feed = re.findall(r'入口\s*a\s*摩尔分(?:数|率)\s*(?:为|=|:)?\s*('+NUMBER+r')\s*(%?)',q)
    conversion = re.findall(r'目标\s*a\s*转化率(?:固定)?\s*(?:为|=|:)?\s*('+NUMBER+r')\s*(%?)',q)
    laws = re.findall(r'-\s*r_?a\s*=\s*k\s*c_?a\s*(?:\^\s*)?('+NUMBER+r')\b',q)
    times = re.findall(r'总压(?:变为|提高到|降为)(?:原来的?)?\s*('+NUMBER+r')\s*倍',q)
    if re.search(r'总压(?:加倍|翻倍)',q):
        times.append('2')
    if any(len(items)!=1 for items in (equation,feed,conversion,laws,times)) or equation[0][2]=='a':
        return None
    try:
        a,product,_ = equation[0]
        y,x = (number(values[0][0])/(100 if values[0][1] else 1) for values in (feed,conversion))
        order,factor = number(laws[0]),number(times[0])
        if not 0<x<1 or factor<=0:
            return None
        balance = gas({'a':a or '1','p':product or '1','x':str(x),'y':str(y)}).values
        epsilon = balance['epsilon']
        molar,volumetric = factor**(-order),factor**(1-order)
        if not all(math.isfinite(v) and v>0 for v in (molar,volumetric)):
            return None
    except (ValueError,ArithmeticError):
        return None
    total = ('1' if not epsilon else f'1{epsilon:+.10g}X')
    return (f'以 A 的消耗定义 X。每消耗 1 mol A，总摩尔量变化 δ={balance["delta"]:.10g}。'
            f'ε=y_A0δ={epsilon:.10g}，F_T/F_T0=1+εX={total}，C_A/C_A0=(1−X)/({total})。'
            f'平推 V=F_A0/(k C_A0^{order:.10g})·∫₀ˣ[({total})/(1−X)]^{order:.10g} dX。'
            '固定组成、温度和目标转化率时，积分因子相同，C_A0 随总压成比例。'
            f'令 λ=P₂/P₁={factor:.10g}。固定入口总摩尔流量使 F_A0 相同，V₂/V₁=λ^(−n)={molar:.10g}；'
            f'固定入口总体积流量使 F_A0 随 P 成比例，V₂/V₁=λ^(1−n)={volumetric:.10g}。')


def reversible_gas_basis_evidence(question):
    """Transform explicit forward and reverse monomials without changing their orders."""
    q=normalize_numeric_text(question)
    if not (all(term in q for term in ('理想气体','恒总压','单反应','转化率','分压','进料摩尔分率'))
            and re.search(r'恒温|等温',q)):
        return None
    if re.search(r'非等温|非理想|变总压|压降|气相逸度|副反应|阶段补料|并行反应',q):
        return None
    term=r'(?:[1-9]\d*\s*)?[a-z]'
    side=term+r'(?:\s*\+\s*'+term+r')*'
    scheme=re.findall(r'(?<![a-z\d_+\.])('+side+r')\s*(?:⇌|↔|⇄|<=>)\s*('+side+r')(?![a-z\d_.]|\s*\+)',q)
    symbol=r'c_?([a-z])(?:\s*\^?\s*([1-9]\d*))?'
    monomial=r'c_?[a-z](?:\s*\^?\s*[1-9]\d*)?'
    product=monomial+r'(?:\s*[·*]?\s*'+monomial+r')*'
    rate=re.findall(r'-\s*r_?([a-z])\s*=\s*k_?f\s*[·*]?\s*('+product+r')\s*-\s*k_?r\s*[·*]?\s*('+product+r')'+CLAUSE_END,q)
    readings=re.findall(r'(?<![a-z\d_])y_?([a-z])0\s*=\s*('+NUMBER+r')'+PERCENT,q)
    target=re.findall(r'(?<![a-z\d_])x\s*=\s*('+NUMBER+r')'+PERCENT,q)
    if len(scheme)!=1 or len(rate)!=1 or not readings or len(target)>1:
        return None

    def powers(text,pattern):
        result=Counter()
        for component,amount in re.findall(pattern,text):
            result[component]+=int(amount or '1')
        return result

    try:
        lhs,rhs=Counter(),Counter()
        for side_text,counts in zip(scheme[0],(lhs,rhs)):
            for amount,component in re.findall(r'(?:(\d+)\s*)?([a-z])',side_text):
                counts[component]+=int(amount or '1')
        basis,forward,reverse=rate[0]
        forward_orders=powers(forward,symbol)
        reverse_orders=powers(reverse,symbol)
        if (basis not in lhs or lhs.keys() & rhs.keys() or not forward_orders or not reverse_orders
                or not forward_orders.keys()<=lhs.keys() or not reverse_orders.keys()<=rhs.keys()):
            return None
        given={component:number(value)/(100 if percent else 1) for component,value,percent in readings}
        participants=lhs.keys()|rhs.keys()
        if len(given)!=len(readings) or not participants<=given.keys() or ('惰性' not in q and given.keys()-participants):
            return None
        species=[basis]+[component for component in given if component!=basis]
        y0=[given[component] for component in species]
        if not math.isclose(math.fsum(y0),1,rel_tol=0,abs_tol=1e-11):
            return None
        signed=[rhs[component]-lhs[component] for component in species]
        inputs={'nu':','.join(map(str,signed)),'y':','.join(format(value,'.17g') for value in y0)}
        _,_,_,bounds=gas_feed(inputs)
        trial=None
        if target:
            x=number(target[0][0])/(100 if target[0][1] else 1)
            v=1+bounds['epsilon']*x
            if not 0<=x<=bounds['x_max'] or not v>0:
                return None
            xi=y0[0]*x/(-signed[0])
            trial=[max(0,y+nu*xi)/v for y,nu in zip(y0,signed)]
            if not math.isclose(math.fsum(trial),1,rel_tol=0,abs_tol=1e-10):
                return None
    except (ValueError,ArithmeticError):
        return None

    def product_of(orders,prefix):
        return ' '.join(f'{prefix}_{name.upper()}'+(f'^{n}' if n>1 else '') for name,n in orders.items())

    nf,nr=map(sum,(forward_orders.values(),reverse_orders.values()))
    b=basis.upper()
    species_note='、'.join(f'ν_{name.upper()}={nu}' for name,nu in zip(species,signed))
    explanation=(f'ν 取生成正、消耗负。{species_note}。以 1 mol 初始混合物为基准，'
                 f'Ξ=y_{b}0 X/{-signed[0]}，v=1+Σν_i Ξ=1+({bounds["epsilon"]:.10g})X。'
                 '气相组成 y_i=(y_i0+ν_i Ξ)/v，同温恒总压下 v 也等于体积比。'
                 f'把 C_i=p_i/(RT) 代入题给经验动力学，−r_{b}=k_f {product_of(forward_orders,"p")}/(RT)^{nf}'
                 f'−k_r {product_of(reverse_orders,"p")}/(RT)^{nr}。'
                 f'再代 p_i=P y_i 可得 −r_{b}=k_f(P/RT)^{nf} {product_of(forward_orders,"y")}'
                 f'−k_r(P/RT)^{nr} {product_of(reverse_orders,"y")}。'
                 f'换为 C_i=(C_i0+ν_i C_{b}0 X/{-signed[0]})/v。'
                 f'记 B_i=C_i0+ν_i C_{b}0 X/{-signed[0]}，'
                 f'则 −r_{b}=k_f {product_of(forward_orders,"B")}/v^{nf}−k_r {product_of(reverse_orders,"B")}/v^{nr}。'
                 '初始产物量随对应 B_i 保留。')
    if trial is not None:
        row='、'.join(f'y_{name.upper()}={quantity:.10g}' for name,quantity in zip(species,trial))
        explanation+=f'X={x:.10g} 时 v={v:.10g}，{row}。各摩尔分率之和为 1。'
    explanation+=f'在 T 和 X 固定时，若压力乘以 λ，两个单向项分别乘 λ^{nf} 和 λ^{nr}。'
    if re.search(r'总压加倍|压力加倍|增加一倍',q):
        factors=[str(2**power) if power<=20 else f'2^{power}' for power in (nf,nr)]
        explanation+=f'加倍时分别乘 {factors[0]} 和 {factors[1]}。'
    return explanation


def checked_integral(function, upper):
    """Compare whole and bisected Simpson estimates over each subinterval."""
    if upper == 0:
        return 0.0

    def refine(lo, hi, left, middle, right, estimate, depth):
        mid = (lo + hi)/2
        inner_left = function((lo + mid)/2)
        inner_right = function((mid + hi)/2)
        first = (mid - lo)*(left + 4*inner_left + middle)/6
        second = (hi - mid)*(middle + 4*inner_right + right)/6
        combined = first + second
        require(math.isfinite(combined) and combined >= 0, '积分超出数值范围，请检查单位及速率。')
        difference = combined - estimate
        if abs(difference) <= 15 * (2e-10*combined + 1e-14*(hi-lo)/upper):
            return combined + difference/15
        require(depth < 30, '积分加密后仍不收敛，请检查是否过于接近平衡或耗尽极限。')
        return (refine(lo, mid, left, inner_left, middle, first, depth+1)
                + refine(mid, hi, middle, inner_right, right, second, depth+1))

    left, middle, right = function(0), function(upper/2), function(upper)
    estimate = upper*(left + 4*middle + right)/6
    return refine(0, upper, left, middle, right, estimate, 0)


def gas_state(data):
    p = fields({k:v for k,v in data.items() if k not in ('nu','y')},'x tr pr')
    require(p['tr']>0 and p['pr']>0, '绝对温度比 tr 和绝对压力比 pr 须为正。')
    mole = stoichiometry({key:data[key] for key in ('nu','y','x') if key in data}).values
    total = 1 + mole['epsilon']*p['x']
    flow = total*p['tr']/p['pr']
    require(flow>0 and math.isfinite(flow), '体积流量比超出数值范围，请核对量级。')
    result = dict(x=p['x'],epsilon=mole['epsilon'],ft_ratio=total,q_ratio=flow,ratio=(1-p['x'])/flow)
    return Solution(result,'理想气体、稳态单反应。先由气相计量得 F_T/F_T0=1+ε_AX，'
                    '再由温度比 T/T₀ 与压力比 P/P₀ 得 q/q₀=(F_T/F_T0)(T/T₀)/(P/P₀)。'
                    'C_A/C_A₀=(F_A/F_A₀)/(q/q₀)=(1−X)/(q/q₀)，这是给定位置的局部状态。',
                    '[R-GASREACTOR] 反应工程2.1.pdf PDF 第 27–31 页')


def gas_reactor(mode, data):
    nu, y, _, info = gas_feed(data)
    basis = data.get('basis', '消耗')
    require(basis in ('消耗', '进度'), '速率基准 basis 选消耗（−r_A）或进度（总反应式速率）。')
    selected = {key for key in ('n', 'k', 'kf', 'kr') if key in data}
    reversible = selected == {'kf', 'kr'}
    require(reversible or selected == {'n', 'k'},
            '速率式选 n、k（A 幂律）或 kf、kr（按所填计量幂次的正逆速率）。')
    supplied = set(data)
    require(({'q', 'c0'} <= supplied and not {'pt', 'fa'} & supplied)
            or ({'pt', 'fa'} <= supplied and not {'q', 'c0'} & supplied),
            '反应器基准选 q 和 c0（浓度式）或 pt 和 fa（分压式）。')
    pressure = 'pt' in data
    dimensions = 'pt fa' if pressure else 'q c0'
    rate_fields = 'kf kr' if reversible else 'n k'
    values = fields({k:v for k,v in data.items() if k not in ('nu', 'y', 'basis')},
                    'x '+dimensions+' '+rate_fields, 'd')
    x = values['x']
    require(0 <= x < 1, 'A 的目标转化率应在 [0,1)，避免直接代入耗尽端点。')
    require(x < info['x_max'], '目标转化率达到或超出至少一种反应物的耗尽极限。')
    require(all(values[key] > 0 for key in dimensions.split()), '入口浓度、流量或总压须为正。')
    require(all(values[key] > 0 for key in ('kf', 'kr') if key in values)
            and (reversible or values['k']>0), '速率常数须为正。')
    pfr = mode == '气相平推'
    require('d' not in values or (pfr and values['d']>0), '内径 d 仅用于平推管，须为正（m）。')

    scale = values['pt'] if pressure else values['c0']/y[0]
    fa = values['fa'] if pressure else values['q']*values['c0']
    a = -nu[0]
    epsilon = info['epsilon']
    coefficient = a if basis=='进度' else 1.0

    def state(z):
        factor = 1 + epsilon*z
        require(factor>0, '总摩尔流率或体积流量不能为非正。')
        extent = y[0]*z/a
        moles = [y[0]*(1-z), *(yi+vi*extent for yi,vi in zip(y[1:],nu[1:]))]
        require(min(moles) >= 0, '至少一种反应物的出口摩尔数为负。')
        return [scale*yi/factor for yi in moles]

    def log_rate(z):
        at = state(z)
        if not reversible:
            return math.log(coefficient) + math.log(values['k']) + values['n']*math.log(at[0])
        forward = math.log(values['kf'])
        reverse = math.log(values['kr'])
        for amount, vi in zip(at, nu):
            if vi<0:
                forward += -vi*math.log(amount)
            elif vi>0:
                reverse += vi*math.log(amount) if amount>0 else -math.inf
        require(forward-reverse>2e-13, '净消耗率已为零、过于接近平衡或已反向，无法达到该正向转化率。')
        return math.log(coefficient) + forward + math.log(-math.expm1(reverse-forward))

    log_rate(0)
    rate = math.exp(log_rate(x))
    require(rate > 0, '出口正消耗速率超出可计算的正数范围。')
    if pfr:
        volume = checked_integral(lambda z: fa*math.exp(-log_rate(z)), x)
        balance = 'dV/dX=F_A0/(−r_A)，沿程用局部组成计算净速率，积分已加密核对。'
    else:
        volume = fa*x/rate
        require(math.isclose(volume*rate,fa*x,rel_tol=2e-11), '出口速率回代物料衡算未闭合。')
        balance = 'V(−r_A)_out=F_A0 X，采用出口组成，已回代物料衡算。'
    result = dict(x=x, x_max=info['x_max'], epsilon=epsilon, q_ratio=1+epsilon*x,
                  fa_in=fa, r_out=rate, v=volume)
    result['pa' if pressure else 'ca'] = state(x)[0]
    if not pressure:
        result['tau'] = volume/values['q']
    if 'd' in values:
        result['length'] = (volume/1000)/(math.pi*values['d']**2/4)
    rate_note = ('局部正、逆项取题给计量对应的幂次，净速率取两项之差，并校核净消耗方向。'
                 if reversible else '局部速率按题给 A 幂律。')
    basis_note = ('将总反应式速率乘 A 的消耗计量数换成 −r_A。'
                  if basis=='进度' else '输入率式按体积和 A 的净消耗计。')
    return Solution(result,
                    '理想气体、恒温恒压、稳态、单一反应，无回流。'
                    '以入口混合气为基准，q/q₀=1+ε_A X；各反应物和产物对总摩尔流率归一后换为浓度或分压。'
                    +rate_note+basis_note+balance,
                    '[R-GASREACTOR] 反应工程2.1.pdf PDF 第 29–31 页；反应工程3.1.pdf PDF 第 12–14、18–23 页')


def packed_bed_effectiveness_evidence(question):
    """Infer a constant first-order bed effectiveness from a single conversion."""
    q = normalize_numeric_text(question)
    if not (all(term in q for term in ('理想气体','固定床','稳态','一级','有效因子'))
            and re.search(r'等温|恒温',q) and re.search(r'等压|恒压',q)
            and re.search(r'忽略外(?:扩散|传质|膜)|外(?:扩散|传质|膜)(?:阻力)?可忽略',q)
            and re.search(r'(?:催化剂填充体积|床层体积)(?:为|作|作为)(?:速率)?基准',q)
            and re.search(r'有效因子.{0,10}(?:恒定|不变|为常数)|(?:恒定|常数)有效因子',q)):
        return None
    if re.search(r'非等温|非等压|非理想|非一级|变温|温度(?:随|变化)|不可忽略|串联|并联|副反应|回流|'
                 r'不同压|非同压|压降(?:明显|不可忽略)|压力(?:随|变化)|进度(?:速率|基准)|质量(?:速率|基准)',q):
        return None
    product = r'(?:(?:[1-9]\d*)\s*)?[a-z]'
    scheme = re.search(r'(?<![a-z\d+./])(?:([1-9]\d*)\s*)?a\s*'+ARROW+
                       r'\s*('+product+r'(?:\s*\+\s*'+product+r')*)(?![a-z\d]|\s*\+)',q)
    if not scheme or len(re.findall(ARROW,q))!=1 or re.search(r'[\d+]\s*$',q[:scheme.start()]):
        return None
    products = re.findall(r'(?:(\d+)\s*)?([a-z])',scheme[2])
    if any(species=='a' for _,species in products):
        return None
    if not re.search(r'[-]\s*r_?a\s*=\s*k\s*(?:[·*]\s*)?c_?a(?![a-z\d_])',q):
        return None
    feed = re.findall(r'(?:进料|入口)\s*a\s*(?:与|和)\s*惰性(?:稀释剂|气体|组分)?'
                      r'(?:的)?摩尔比\s*(?:为|=|:)?\s*('+NUMBER+r')\s*[:∶]\s*('+NUMBER+r')'+CLAUSE_END,q)
    specified = list(re.finditer(r'(?:进料|入口)\s*a\s*(?:的)?摩尔分(?:数|率)\s*(?:为|=|:)\s*('+NUMBER+r')'+PERCENT,q))
    if len(feed)+len(specified)!=1:
        return None
    volume_unit = r'(m\^?3|l)'
    temperature_unit = r'(k|°\s*c)'
    value = r'\s*(?:为|是|=|:)?\s*('+NUMBER+r')\s*'
    volumes = re.findall(r'(?:催化剂填充体积|床层体积|固定床体积)'+value+volume_unit+CLAUSE_END,q)
    ref_flow = re.findall(r'同压\s*('+NUMBER+r')\s*'+temperature_unit+
                          r'\s*(?:时的|下的|的)\s*(?:入口|进料)体积流量'+value+volume_unit+r'\s*/\s*'+TIME+CLAUSE_END,q)
    temperature = re.findall(r'(?:操作|反应)?温度'+value+temperature_unit+CLAUSE_END,q)
    conversion = list(re.finditer(r'出口(?:\s*a\s*(?:的)?)?转化率\s*(?:为|=|:)?\s*('+NUMBER+r')'+PERCENT,q))
    k = rate_per_minute(q,'k')
    if k is None or any(len(group)!=1 for group in (volumes,ref_flow,temperature,conversion)):
        return None
    scales = {'m3':1,'m^3':1,'l':.001}

    def kelvin(reading, units):
        return number(reading)+(0 if units=='k' else 273.15)

    try:
        if feed:
            reactant,inert = (number(ratio) for ratio in feed[0])
            if reactant<=0 or inert<0:
                return None
            y = reactant/(reactant+inert)
        else:
            if '惰性' not in q:
                return None
            y = number(as_fraction(specified[0]))
        ref,ref_units,flow,flow_units,between = ref_flow[0]
        t_ref,t = kelvin(ref,ref_units),kelvin(*temperature[0])
        bed,bed_units = volumes[0]
        x = number(as_fraction(conversion[0]))
        v,k_hour = number(bed)*scales[bed_units],number(k)*60
        if min(t_ref,t,v,k_hour,number(flow))<=0 or not 0<x<1:
            return None
        q_in = number(flow)*scales[flow_units]*3600/TIME_IN_SECONDS[between]*(t/t_ref)
        tau = v/q_in
        signed_coefficients = '-'+(scheme[1] or '1')+','+','.join(n or '1' for n,_ in products)
        composition = stoichiometry(dict(nu=signed_coefficients,y=','.join((str(y),*['0' for _ in products])),
                                        x=str(x))).values
        epsilon,delta = composition['epsilon'],composition['delta']
        log_conversion = -math.log1p(-x)
        integral = log_conversion+epsilon*(log_conversion-x)
        eta = integral/(tau*k_hour)
        if not all(map(math.isfinite,(q_in,tau,eta))) or eta<=0:
            return None
    except (ArithmeticError,ValueError):
        return None
    check = ('在一级内扩散模型下应有 0<η≤1。此值超出范围，请复核体积、外扩散和速率基准。'
             if eta>1+1e-10 else 'η 无量纲，落在一级内扩散模型的物理区间。')
    factor = f'(1{epsilon:+.10g}X)'
    return (f'入口测量与反应为同一压强，用绝对温度换体积流量，Q₀=Q_ref·T/T_ref={q_in:.10g} m³/h，'
            f'τ=V_bed/Q₀={tau:.10g} h。每消耗一摩尔 A 的总气量增量 δ_A={delta:.10g}，'
            f'入口 y_A0={y:.10g}，ε_A=y_A0δ_A={epsilon:.10g}。局部 Q=Q₀{factor}，'
            f'C_A=C_A0(1−X)/{factor}。稳态 F_A0 dX=η k C_A dV_bed，'
            f'用 F_A0=Q₀C_A0 得 η k τ=∫₀ˣ(1+ε_A X)/(1−X)dX=−(1+ε_A)ln(1−x)−ε_A x={integral:.10g}，'
            f'所以 η={eta:.10g}。'+check)


def reaction_model(data):
    model = data.get('model', '')
    require(model in ('batch', 'pfr', 'cstr'), 'model 选 batch（间歇）、pfr（平推）或 cstr（单台全混）。')
    require(model != 'batch' or 'q' not in data, '流量 q 仅用于连续反应器。')
    return model


def time_values(result, time, model, p):
    result['t' if model=='batch' else 'tau'] = time
    if 'q' in p:
        require(p['q']>0, '入口体积流量 q 须为正（L/min）。')
        result['v'] = p['q']*time


def parallel_reactions(data):
    model = reaction_model(data)
    require({'n', 'k'} <= data.keys(), '需要同一顺序填写支路的 n 和 k。')
    orders, constants = ([number(value) for value in data[key].split(',')] for key in ('n', 'k'))
    require(len(orders)==len(constants) and len(orders)>=2, 'n、k 列的支路数须相同且至少为两条。')
    require(min(orders)>=0 and min(constants)>0, '支路级数须为非负，速率常数须为正。')
    p = fields({k:v for k,v in data.items() if k not in ('model','n','k')},
               'target c0','x peak q')
    require(p['target'].is_integer() and 1<=p['target']<=len(orders), 'target 填目标产物的支路序号。')
    require(('peak' in p)!=('x' in p) and p.get('peak',1)==1, '给出目标转化率 x 或选择 peak=1 求最大产物浓度。')
    x, c0 = p.get('x',1), p['c0']
    require(0<=x<=1 and c0>0, '转化率须在 [0,1]，进料浓度为正。')
    require(x<1 or 0 in orders or 'peak' in p, '达到耗尽端点时所有支路速率为零，请提供低于 100% 的目标。')
    target = int(p['target'])-1

    lowest = min(orders)

    def scaled_rates(c):
        # Removing the common C^lowest gives the one-sided fractions even at depletion.
        return [k*c**(n-lowest) for k,n in zip(constants,orders)]

    def at_concentration(c):
        scaled = scaled_rates(c)
        total = math.fsum(scaled)
        require(total>0 and math.isfinite(total), '支路速率超出可计算范围。')
        return c**lowest*total, scaled[target]/total

    def local(z):
        return at_concentration(c0*(1-z))

    optimization = ''
    if 'peak' in p:
        if model=='cstr' and orders[target]>min(orders):
            lo,hi=0.,c0
            for _ in range(100):
                c=(lo+hi)/2
                rates=[k*c**n for k,n in zip(constants,orders)]
                mean_order=math.fsum(n*r for n,r in zip(orders,rates))/math.fsum(rates)
                if (orders[target]-mean_order)*(c0-c)>c:
                    lo=c
                else:
                    hi=c
            x=1-(lo+hi)/(2*c0)
            require(0<x<1,'最佳点太接近端点，无法确认数值。')
            optimization='最大化 (C_A0−C_A)φ(C_A)。其对 ln C_A 的对数导数为 n_target−平均级数−C_A/(C_A0−C_A)，随 C_A 严格递减，故内部零点是最大值。'
        else:
            optimization=('目标级数为最低级数，出口目标分率随转化率不减。' if model=='cstr'
                          else '沿程每消耗一份 A 都生成非负量的目标产物。')+'最大产物浓度取耗尽侧极限。'
    exit_rate, fraction = local(x)
    if model=='cstr':
        time = c0*x/exit_rate if exit_rate else None
        yield_p = x*fraction
        balance = '全混釜取出口的瞬时分率，Y_P=X·φ_out，并用出口总耗率算空时。'
    else:
        time = checked_integral(lambda z: c0/local(z)[0], x) if exit_rate else None
        if x == 1:
            # C=C0*u^4 regularizes fractional powers at the integration endpoint.
            yield_p = checked_integral(lambda u: 4*u**3*at_concentration(c0*u**4)[1], 1.)
            if 0 < lowest < 1:
                # C=C0*u^(4/(1-m)); cancel C^m algebraically before evaluating at zero.
                exponent = 4/(1-lowest)
                scale = exponent*c0**(1-lowest)
                time = checked_integral(lambda u: scale*u**3/math.fsum(scaled_rates(c0*u**exponent)), 1.)
        else:
            yield_p = checked_integral(lambda z: local(z)[1], x)
        balance = '对局部瞬时分率沿 X 积分得 Y_P，并对 C_A0/总 A 耗率积分。'
    require(0<=yield_p<=x+1e-10, '生成量超出 A 消耗量，物料衡算未通过。')
    result = dict(x=x, ca=c0*(1-x), s_inst=fraction, product=c0*yield_p, yield_p=yield_p)
    if x>0:
        result['selectivity'] = yield_p/x
    if time is not None:
        time_values(result, time, model, p)
    else:
        require(p.get('q',1)>0, '流量须为正。')
    endpoint = ''
    if x == 1:
        endpoint = ('耗尽端点的所需时间有限，已积分给出。' if time is not None
                    else '浓度取耗尽侧极限，到达该端点所需的时间或空时为无限大。')
    laws = [f'{k:g}·C^{n:g}' for k,n in zip(constants,orders)]
    balance += f' 以 C 表示 A 浓度，φ(C)={laws[target]}/('+' + '.join(laws)+')。'
    if model == 'cstr':
        balance += f' 产物浓度=(C₀−C)φ(C)，计算的出口 C={c0*(1-x):.8g} mol/L。'
    else:
        balance += f' 产物浓度=∫φ(C)dC，积分从出口 C={c0*(1-x):.8g} 到入口 C₀={c0:.8g} mol/L。'
    return Solution(result,
                    '等温、间歇恒容或连续恒体积流量。公共反应物 A 的不可逆支路各按一对一生成对应产物，入口无产物。'
                    's_inst 是目标产物生成速率除以总 A 耗率，yield_p 按 A 投料，selectivity 按已耗 A。'
                    +balance+optimization+endpoint,
                    '[R-PARALLEL] 反应工程3.3.pdf PDF 第 23–26 页；作业答案.pdf PDF 第 5 页 T03-10')


def parallel_product_evidence(question):
    """Cross-check product from an explicitly specified set of parallel power laws."""
    q = normalize_numeric_text(question)
    if not (re.search(r'恒密度|等密度|恒体积流量',q) and '不可逆' in q and '平行' in q
            and re.search(r'一对一|1\s*[:∶]\s*1',q) and re.search(r'入口无产物|(?:进料|入口)(?:只有|仅含)\s*a',q)
            and re.search(r'理想平推流|理想活塞流|理想\s*pfr',q)
            and re.search(r'全混|\bcstr\b',q)):
        return None
    if re.search(r'非恒|不恒|变密度|非等密度|(?<!不)可逆|非理想|连串|回流|非等温|变温|串联',q):
        return None
    reaction = r'(?<![a-z\d+./])a\s*'+ARROW+r'\s*([a-z])(?![a-z\d_]|\s*\+)'
    matches = list(re.finditer(reaction,q))
    if any(re.search(r'[\d+]\s*$',q[:match.start()]) for match in matches):
        return None
    products = [match[1] for match in matches]
    if (len(products)<2 or len(products)!=len(set(products)) or 'a' in products
            or len(products)!=len(re.findall(ARROW,q))):
        return None
    terms = re.findall(r'(?<![a-z\d_])r_?([a-z])\s*=\s*([^,;。、!?\n]+)',q)
    if len(terms)!=len(products) or {species for species,_ in terms}!=set(products):
        return None
    target = re.findall(r'出口\s*c_?([a-z])(?![a-z\d_])|目标产物\s*([a-z])(?![a-z\d_])',q)
    if len(target)!=1 or not any(symbol in products for symbol in target[0]):
        return None
    species = next(symbol for symbol in target[0] if symbol)

    concentration_unit = r'(kmol\s*/\s*m\^?3|(?:mmol|mol)\s*/\s*(?:l|m\^?3))'
    basis = re.findall(r'以\s*'+concentration_unit+r'\s*代入浓度',q)
    bounds = [re.findall(r'(?<![a-z\d_])c_?a_?'+end+r'\s*=\s*('+NUMBER+r')\s*'
                        +concentration_unit+CLAUSE_END,q) for end in ('0','f')]
    if len(basis)>1 or any(len(matches)!=1 for matches in bounds):
        return None
    units = {re.sub(r'\s|\^','',matches[0][1]) for matches in bounds}
    if len(units)!=1:
        return None
    unit = units.pop()
    if basis and re.sub(r'\s|\^','',basis[0])!=unit:
        return None
    try:
        laws = {}
        for product,term in terms:
            pure = re.fullmatch(NUMBER,term.strip())
            power = re.fullmatch(r'('+NUMBER+r')?\s*(?:[·*]\s*)?c_?a(?:\s*\^?\s*('+NUMBER+r'))?',term.strip())
            if pure:
                laws[product] = (number(pure[0]),0)
            elif power:
                laws[product] = (number(power[1] or '1'),number(power[2] or '1'))
        if set(laws)!=set(products):
            return None
        start,end = (number(matches[0][0]) for matches in bounds)
        if not 0<end<start:
            return None
        parameters = dict(
            k=','.join(str(laws[p][0]) for p in products), n=','.join(str(laws[p][1]) for p in products),
            c0=str(start),x=str((start-end)/start),target=str(products.index(species)+1))
        plug,mixed = [parallel_reactions(dict(parameters,model=model)).values['product']
                      for model in ('pfr','cstr')]
    except (ValueError,ArithmeticError):
        return None
    display = unit.replace('m3','m³').replace('/l','/L')
    product = species.upper()
    return (f'一对一不可逆平行支路的总 A 耗率为 Σr_i。将局部目的产物份额写为 φ_{product}=r_{product}/Σr_i。'
            f'平推流由两组分沿程物料衡算消去流量和体积，C_{product}=∫_{{C_Af}}^{{C_A0}}φ_{product}(C_A)dC_A='
            f'{plug:.10g} {display}。全混釜中两种组分的速率都取出口组成，'
            f'C_{product}=(C_A0−C_Af)φ_{product}(C_Af)={mixed:.10g} {display}。'
            f'两结果均位于 0 至 C_A0−C_Af={start-end:.10g} {display} 之间。')


def series_reactions(data):
    model = reaction_model(data)
    p = fields({k:v for k,v in data.items() if k!='model'},
               'k1 k2 c0','t peak q tanks dh1 dh2')
    k1, k2, c0 = p['k1'], p['k2'], p['c0']
    require(k1>0 and k2>0 and c0>0, '两步一级速率常数和入口浓度须为正。')
    require(('peak' in p)!=('t' in p), '只填写一个 t 或 peak=1。')
    require(p.get('peak',1)==1 and p.get('t',0)>=0, '需填 peak=1 或非负时间 t。')
    tanks=p.get('tanks',1.)
    require(tanks>=1 and tanks.is_integer() and ('tanks' not in p or model=='cstr'),
            'tanks 只用于等容全混釜，填写正整数釜数。')
    require(tanks==1 or 'peak' not in p,'多釜串联按给定总空时 t 计算。')
    if 'dh1' in p or 'dh2' in p:
        require({'dh1','dh2','q'}<=p.keys() and model!='batch','连续装置放热率需要 q、dh1 和 dh2。')
    high, low = max(k1,k2), min(k1,k2)
    gap = high-low
    if 'peak' not in p:
        time = p['t']
    elif model=='cstr':
        time = 1/(math.sqrt(k1)*math.sqrt(k2))
    elif gap == 0:
        time = 1/k1
    elif gap<low:
        time = math.log1p(gap/low)/gap
    else:
        time = (math.log(high)-math.log(low))/gap
    require(math.isfinite(time), '时间超出数值范围，请检查速率常数。')

    if model=='cstr':
        per_tank = time/tanks
        log_a = -tanks*math.log1p(k1*per_tank)
        left, x = math.exp(log_a), -math.expm1(log_a)
        if tanks==1:
            product = x/(1+k2*time)
        elif gap==0:
            product=left*(k1*time/(1+k1*per_tank))
        else:
            d=tanks*math.log1p(gap*per_tank/(1+low*per_tank))
            product=(k1/gap)*math.exp(-tanks*math.log1p(low*per_tank))*(-math.expm1(-d))
        balance = '联立两组分稳态衡算，P/C_A0=k1·τ/[(1+k1·τ)(1+k2·τ)]，其最大值在 τ=1/√(k1k2)。'
        if tanks>1:
            balance = f'{tanks:g} 个串联等容全混釜，各釜空时 θ=τ/N={per_tank:g} min。逐釜 A_i=A_(i−1)/(1+k1θ)，P_i=(P_(i−1)+k1θ A_i)/(1+k2θ)。'
    else:
        left = math.exp(-k1*time)
        x = -math.expm1(-k1*time)
        if gap == 0:
            kt = k1*time
            product = kt*left if math.isfinite(kt) else 0.0
        else:
            product = (k1/gap)*math.exp(-low*time)*(-math.expm1(-gap*time))
        balance = ('A 一阶衰减，dC_P/dt=k1 C_A−k2 C_P。内点峰值令两项相等。'
                   'k1≠k2 时 t*=ln(k2/k1)/(k2−k1)，等速率常数时 C_P/C_A0=k1·t·exp(−k1·t)，t*=1/k1。')
    require(0<=product<=x+1e-12 and math.isclose(left+x,1,abs_tol=1e-12),
            '产物分率与 A 转化率未通过物料闭合检查。')
    result = dict(x=x, ca=c0*left, cp=c0*product, cs=c0*max(0,x-product), yield_p=product)
    if x>0:
        result['selectivity'] = product/x
    if k1*left>0:
        selectivity = 1-(k2*product)/(k1*left)
        if math.isfinite(selectivity):
            result['s_inst'] = selectivity
    time_values(result, time, model, p)
    if 'dh1' in p:
        result['heat_kw']=-c0*p['q']*(p['dh1']*x+p['dh2']*max(0,x-product))/60
        balance+='两步进度流率分别为 F_A0 X 和 F_A0(X−Y_P)，乘相应反应焓后求和。dh 用 kJ/mol，放热取正，结果为 kW。'
    return Solution(result,
                    '等温、单一一级不可逆连串 A→P→S，均为 1∶1，入口无 P 或 S。'
                    '间歇恒容，连续恒体积流量。s_inst 为 P 净生成速率除以 A 耗率，selectivity 按已耗 A 计。'
                    +balance,
                    '[R-SERIES] 反应工程2.1.pdf PDF 第 24–26 页；反应工程3.3.pdf PDF 第 30–32 页；手册 [064]')


def series_tracer(data):
    """Use a normalized Erlang RTD to infer the equal-tank cascade."""
    p = fields(data, 'coef power decay v q c0 k1 k2 dh1 dh2')
    power, decay, coef = p['power'], p['decay'], p['coef']
    require(power.is_integer() and power >= 0 and min(decay, coef, p['v'], p['q']) > 0,
            '等容釜串联要求 t 的幂为非负整数，衰减常数、系数、体积、流量均为正。')
    tanks = int(power) + 1
    log_area = math.log(coef) + math.lgamma(tanks) - tanks*math.log(decay)
    require(abs(log_area) <= .001, '所给 E(t) 的积分不为 1，请核对系数、时间单位和示踪曲线。')
    mean = tanks/decay
    nominal = p['v']/p['q']
    require(math.isclose(mean, nominal, rel_tol=.003),
            f'示踪均值 {mean:.7g} min 与 V/q={nominal:.7g} min 不一致，请核对有效体积、流量、旁路或死区。')
    params = {k: data[k] for k in ('q', 'c0', 'k1', 'k2', 'dh1', 'dh2')}
    single = series_reactions(dict(params, model='cstr', t=str(nominal)))
    traced = series_reactions(dict(params, model='cstr', t=str(mean), tanks=str(tanks)))
    values = dict(n_tanks=tanks, tracer_mean=mean, tracer_variance=tanks/decay**2,
                  stage_tau=1/decay, single_x=single.values['x'],
                  single_yield_p=single.values['yield_p'], single_heat_kw=single.values['heat_kw'],
                  traced_x=traced.values['x'], traced_yield_p=traced.values['yield_p'])
    return Solution(values,
        f'纯 A 进料、等温液相、恒体积流量，两步一对一不可逆一级。单釜 τ=V/q={nominal:.8g} min，'
        'X=k1τ/(1+k1τ)，Y_P=X/(1+k2τ)，均按入口 A 计。放热功率为 '
        '−q C_A0[ΔH₁X+ΔH₂(X−Y_P)]/60，ΔH 用 kJ/mol，放热取正。\n'
        '用 ∫₀∞ t^m exp(−bt)dt=Γ(m+1)/b^(m+1) 核对 E 的面积；其均值=(m+1)/b，'
        '方差=(m+1)/b²，N=均值²/方差=m+1，每釜 θ=1/b。逐级解 A_i=A_prev/(1+k1θ)，'
        'P_i=(P_prev+k1θ A_i)/(1+k2θ)，最后取 X=1−A_N/A_0，Y_P=P_N/A_0。',
        '[R-RTD] 反应工程4.2.pdf 多釜串联模型；[R-SERIES] 反应工程3.3.pdf 第 30–32 页')


def series_peak_proof(q):
    if not ('不可逆' in q and '一级' in q and re.search(r'恒温|等温', q)
            and re.search(r'最大|峰值', q)
            and not re.search(r'非等温|变密度|变容|变流量|(?<!不)可逆|回流|并行|平行|多釜|两台|'
                              r'峰后|选择性|热量|负荷|副反应|速率常数随|\d\s*(?:mol|/|min|h|s)|=\s*[.\d]', q)):
        return None
    scheme = re.search(r'(?<![a-z0-9+])a\s*'+ARROW+r'\s*([a-z])\s*'+ARROW+r'\s*([a-z])(?![a-z0-9+])', q)
    if not scheme or len(set(('a', *scheme.groups()))) != 3 or len(re.findall(ARROW, q)) != 2:
        return None
    mid, end = scheme.groups()
    if not (only_a(q) or re.search(r'入口无\s*'+mid+r'\s*[、,和及]\s*'+end+r'(?![a-z])', q)):
        return None
    if not re.search(r'(?:中间产物|出口|产物)\s*'+mid+r'\s*(?:的|出口|最大|峰值|浓度)', q):
        return None
    model_matches = [m for m, pattern in [('cstr',r'全混|cstr'),('pfr',r'平推|活塞流|pfr'),('batch',r'间歇')]
                     if re.search(pattern,q)]
    if len(model_matches) != 1:
        return None
    model=model_matches[0]
    if model == 'batch':
        if '恒容' not in q:
            return None
    elif not ('稳态' in q and re.search(r'恒密度|等密度|恒体积流量',q)):
        return None
    product = mid.upper()
    equal = bool(re.search(r'速率常数(?:均相等|相等|相同|同为\s*k)|速率常数.{0,4}相等|k1\s*=\s*k2(?!\s*[*+/\d])',q))
    variable = 't' if model=='batch' else 'τ'
    if model == 'cstr':
        lines = [f'取入口 A 浓度为 C₀。稳态全混釜按出口速率衡算，C_A=C₀/(1+k₁τ)，'
                 f'C_{product}(1+k₂τ)=τk₁C_A。',
                 f'故 f=C_{product}/C₀=k₁τ/D，D=(1+k₁τ)(1+k₂τ)。'
                 '求导得 f′=k₁(1−k₁k₂τ²)/D²，导数由正变负。'
                 '所以 τ*=1/√(k₁k₂)，f_max=k₁/(√k₁+√k₂)²。']
        if equal:
            lines.append('代入 k₁=k₂=k，τ*=1/k，f_max=1/4。')
    else:
        lines = [f'令 s={variable}。有 dC_A/ds=−k₁C_A，dC_{product}/ds=k₁C_A−k₂C_{product}，'
                 f'C_A(0)=C₀，C_{product}(0)=0。C_A=C₀ exp(−k₁s)。']
        if equal:
            lines.append(f'代入 k₁=k₂=k，用积分因子 exp(ks) 得 f=C_{product}/C₀=ks exp(−ks)。'
                         f'f′=k exp(−ks)(1−ks)，最大值在 {variable}*=1/k，f_max=1/e。')
        else:
            lines.append(f'当 k₁≠k₂，f=C_{product}/C₀=k₁[exp(−k₁s)−exp(−k₂s)]/(k₂−k₁)。'
                         f'令 k₁C_A=k₂C_{product} 得 {variable}*=ln(k₂/k₁)/(k₂−k₁)，'
                         f'f_max=(k₁/k₂) exp(−k₁{variable}*)。当 k₁=k₂=k，连续极限为 1/k 与 1/e。'
                         '初始产物为零，长时间也趋零，唯一内部驻点为最大值。')
    lines.append(f'所求最大浓度为 C₀ f_max。依据 [R-SERIES]。')
    return '\n'.join(lines)


def series_tracer_question(q):
    if not (all(term in q for term in ('等温液相', '一级', '全混', '放热', '等容多釜', 'e(t)'))
            and re.search(r'纯\s*a\s*进料', q) and re.search(r'a\s*(?:→|->)\s*p\s*(?:→|->)\s*(?!a|p)[a-z](?![a-z0-9+]|\s*\+)', q)
            and not re.search(r'非等温|变密度|回流|(?<!不)可逆|旁路|死区|变流量|循环|初始已有|额外', q)):
        return None
    # Match the whole distribution up to its delimiter to reject sums and truncated exponents.
    distribution = re.search(r'e\(t\)\s*=\s*('+NUMBER+r')\s*[*·]?\s*t(?:\s*\^\s*(\d+))?\s*[*·]?\s*'
                             r'exp\(\s*-('+NUMBER+r')\s*[*·]?\s*t\s*\)\s*[,;。]\s*t\s*用\s*min\b', q)
    volume = re.search(r'有效体积\s*(?:为|=)?\s*('+NUMBER+r')\s*(l|m\^?3)(?![a-z0-9/])', q)
    concentration = assignment(q, r'c_?a_?0', r'\s*(?:mol/l|kmol/m\^?3)(?![a-z0-9])')
    enthalpy = re.search(r'两步反应(?:热|焓)均为\s*('+NUMBER+r')\s*kj/mol(?![a-z])', q)
    flow = inlet_flow(q)
    rates = []
    for label in (r'k_?1', r'k_?2'):
        per = assignment(q, label, r'\s*/\s*'+TIME+r'(?![a-z])')
        rates.append(str(number(per[1])*60/TIME_IN_SECONDS[per[2]]) if per else rate_per_minute(q,label))
    if not all((distribution, volume, concentration, enthalpy, flow, *rates)):
        return None
    v = number(volume[1]) * (1 if volume[2] == 'l' else 1000)
    return series_tracer(dict(coef=distribution[1], power=distribution[2] or '1', decay=distribution[3],
                              v=str(v), q=flow, c0=concentration[1], k1=rates[0], k2=rates[1],
                              dh1=enthalpy[1], dh2=enthalpy[1])).report()


def solve_reactions(mode, data):
    if mode == "连串示踪":
        return series_tracer(data)
    if mode == '气相状态':
        return gas_state(data)
    if mode in ('气相平推','气相全混'):
        return gas_reactor(mode, data)
    if mode == '平行反应':
        return parallel_reactions(data)
    return series_reactions(data)


def assignment(q, label, units=''):
    boundary = r'(?![.0-9])' if units else r'(?![.a-z0-9])'
    pattern = r'(?<![a-z0-9_./])(?:'+label+r')\s*=\s*('+NUMBER+r')'+boundary+units
    matches = list(re.finditer(pattern, q))
    return matches[0] if len(matches)==1 else None


def rate_per_minute(q, label):
    match = assignment(q, label, r'\s*'+TIME+r'\s*\^?\s*\(?-1\)?(?![.\d])')
    return str(number(match[1])*60/TIME_IN_SECONDS[match[2]]) if match else None


def inlet_flow(q):
    match = assignment(q, r'q_?0?', r'\s*(l|m\^?3)\s*/\s*'+TIME+r'(?![a-z])')
    if not match:
        return None
    liters = 1 if match[2]=='l' else 1000
    return str(number(match[1])*liters*60/TIME_IN_SECONDS[match[3]])


def as_fraction(match):
    return str(number(match[1])/(100 if match[2] else 1))


def only_a(q):
    return bool(re.search(r'(?:初始|进料|入口)(?:时|中)?\s*(?:仅含|只含|只有|仅有)(?:反应物)?\s*a(?![a-z0-9_])',q))


def simple_gas_feed(q):
    """A single A-to-P equation and feed with no product."""
    reaction = re.search(r'(?<![a-z0-9.+])(?:(\d+(?:\.\d+)?)\s*)?a\s*'+ARROW
                         +r'\s*(?:(\d+(?:\.\d+)?)\s*)?p(?![a-z0-9.]|\s*\+)',q)
    if not reaction or q[:reaction.start()].rstrip().endswith('+') or len(re.findall(ARROW,q))!=1:
        return None
    if re.search(r'\by_?p_?0\s*=|(?:入口|进料).{0,10}(?:含\s*p|带入产物|已有)',q) or re.search(
            r'(?<![无不未])初始产物|有初始\s*p',q):
        return None
    feed = assignment(q,r'y_?a_?0',PERCENT)
    if not feed:
        feed = re.search(r'(?:入口|进料)\s*a\s*(?:的)?摩尔分(?:数|率)\s*(?:为|=|:)?\s*('
                         +NUMBER+r')'+PERCENT,q)
    if feed:
        y = as_fraction(feed)
        if number(y)<1 and '惰性' not in q:
            return None
    elif only_a(q) or re.search(r'(?:入口|进料)(?:为|是)?\s*纯\s*a(?![a-z0-9_])|纯\s*a\s*进料',q):
        y = '1'
    else:
        return None
    a, p = reaction[1] or '1', reaction[2] or '1'
    return dict(nu=f'-{a},{p}',y=f'{y},0')


CN_DIGITS = '零一二三四五六七八九十'
UNIT_FRACTION = r'(?:\d+(?:\.\d+)?\s*%|[一二三四五六七八九十]分之[一二三四五六七八九十]|[一二三四五六七八九十]成)'


def spoken_fraction(token):
    if token.endswith('%'):
        return float(token[:-1])/100
    if token.endswith('成'):
        return CN_DIGITS.index(token[0])/10
    denominator, numerator = token.split('分之')
    return CN_DIGITS.index(numerator)/CN_DIGITS.index(denominator)


def local_gas_prose(q):
    if not ('理想气体' in q and re.search(r'连续物流|稳态',q) and '入口产物' in q and '惰性' in q
            and re.search(r'体积流量.{0,12}浓度.{0,12}(?:入口|比值)',q)
            and not re.search(r'非理想|表压|摄氏|加料|副反应|管长|容积|反应时间|再求|另求|求压力|消耗率',q)):
        return None
    scheme = re.search(r'反应\s*(?:(\d+(?:\.\d+)?)\s*)?a\s*'+ARROW+r'\s*(?:(\d+(?:\.\d+)?)\s*)?([a-z])\s*[。;,]',q)
    if not scheme or scheme[3]=='a' or len(re.findall(ARROW,q))!=1 or not re.search(r'无入口产物|入口无产物',q):
        return None
    feed = re.findall(r'入口\s*a\s*(?:占|摩尔分数为)\s*('+UNIT_FRACTION+r')\s*[,、]',q)
    extent = re.findall(r'(?:已有|已使|有)\s*('+UNIT_FRACTION+r')\s*a\s*(?:发生)?转化',q)
    ratios = [re.findall(label+r'(?:是|为|达到|降到|升到)入口的\s*('+NUMBER+r')\s*倍',q)
              for label in ('绝对温度','绝对压力')]
    if not all(len(item)==1 for item in (feed,extent,*ratios)):
        return None
    return gas_state(dict(nu='-'+(scheme[1] or '1')+','+(scheme[2] or '1'),
                          y=f'{spoken_fraction(feed[0])},0',x=str(spoken_fraction(extent[0])),
                          tr=ratios[0][0],pr=ratios[1][0])).report()


def gas_fraction_question(q):
    if not ('理想气体' in q and re.search(r'单一反应|单反应|只有一个反应',q)
            and re.search(r'出口|截面',q)
            and re.search(r'摩尔流量.{0,15}(?:入口|剩余分率)',q)
            and re.search(r'(?:求|以及|和|及).{0,22}摩尔分(?:数|率)',q)
            and not re.search(r'非理想|副反应|凝结|液相|加料|回流|混入|不同工况|再求|另求',q)):
        return None
    feed=simple_gas_feed(q)
    extent=re.findall(r'(?:出口)?(?:总)?(?:a\s*)?转化率\s*(?:为|=)?\s*('+NUMBER+r')'+PERCENT,q)
    if not feed or len(extent)!=1:
        return None
    literal,percent=extent[0]
    x=number(literal)/(100 if percent else 1)
    composition=stoichiometry(dict(feed,x=str(x))).values
    y_in=number(feed['y'].split(',')[0])
    total=1+composition['epsilon']*x
    remaining=1-x
    y_out=y_in*remaining/total
    return Solution(dict(fa_ratio=remaining,ft_ratio=total,y_a=y_out),
        '以 1 mol 入口混合气为基准，由反应进度和有符号计量数得到 '
        f'F_T/F_T0=1+ε_A X={total:.9g}，ε_A={composition["epsilon"]:.9g}。'
        f'出口 A 的摩尔流率折算到同一基准为 y_A0(1−X)={y_in*remaining:.9g}。'
        '相对剩余量的分母是 F_A0，F_A/F_A0=1−X；'
        '出口摩尔分数的分母是 F_T，y_A=F_A/F_T=y_A0(1−X)/(F_T/F_T0)。',
        '[R-GASFRACTION] 反应工程2.1.pdf PDF 第 27–31 页')


def batch_volume_comparison_evidence(question):
    """Reduce sealed, isothermal gas batch rates on two volume constraints."""
    q = normalize_numeric_text(question)
    if not (all(term in q for term in ('理想气体','封闭','间歇','恒压','恒容','转化率'))
            and re.search(r'恒温|等温',q) and re.search(r'两(?:种|个)工况|分别|比较',q)):
        return None
    if re.search(r'非恒|非等温|不恒|非理想|变温|绝热|半间歇|开放|开体系|进出料|连续(?:进料|出料)|'
                 r'惰性|初始产物|添加|相变|液相|副反应|串联|平行|(?<!不)可逆|不同初始温度',q):
        return None
    stoich = r'\d+(?:\.\d+)?'
    term = r'(?:'+stoich+r'\s*)?[a-z]'
    side = term+r'(?:\s*\+\s*'+term+r')*'
    scheme = re.findall(r'(?<![a-z\d_+.])('+side+r')\s*'+ARROW+
                        r'\s*('+side+r')(?![a-z\d_+.]|\s*\+)',q)
    picked = re.findall(r'(?<![a-z_])x\s*(?:为|表示|定义为)\s*([a-z])\s*(?:的)?转化率',q)
    initial = re.findall(r'(?:初料|初始(?:进料|气体)?|投料)(?:只有|仅含|仅有|只含)'
                         r'\s*([a-z])\s*(?:[、,]|和|与)\s*([a-z])(?![a-z0-9_]|\s*[、,]\s*[a-z]\b)',q)
    if len(scheme)!=1 or len(picked)!=1 or len(initial)!=1:
        return None
    reaction = {}
    try:
        for sign,segment in zip((-1,1),scheme[0]):
            for amount,species in re.findall(r'('+stoich+r')?\s*([a-z])',segment):
                coefficient = number(amount or '1')
                if species in reaction or coefficient<=0:
                    return None
                reaction[species] = sign*coefficient
    except (ValueError,ArithmeticError):
        return None
    reactants = {species for species,coef in reaction.items() if coef<0}
    a = picked[0]
    if a not in reactants or len(reactants)!=2 or reactants!=set(initial[0]):
        return None
    b = next(item for item in reactants if item!=a)
    b_initial = re.findall(r'(?<![a-z\d_])c_?'+b+r'_?0\s*=\s*('+NUMBER+r')\s*[·*]?\s*'
                            r'c_?'+a+r'_?0(?![a-z\d_^])',q)
    factor = r'c_?([a-z])(?:(?:\s*\^\s*\{?('+stoich+r')\}?)|('+stoich+r'))?'
    beginning = (r'(?:-\s*r_?'+a+r'\s*(?:=|为)|'+a+r'\s*(?:的)?(?:单位体积|单位反应体积)'
                 r'(?:的)?消耗速率(?:为|=))')
    laws = re.findall(beginning+r'\s*k\s*[·*]?\s*'+factor+r'\s*[·*]?\s*'+factor+
                      r'(?=\s*(?:[,;。!?]|$))',q)
    targets = re.findall(r'同一\s*x(?:_?'+a+r')?\s*=\s*('+NUMBER+r')\s*(%?)(?=\s*(?:时|下|[,;。!?]|$))',q)
    if len(b_initial)!=1 or len(laws)!=1 or len(targets)>1:
        return None
    left,power_left,raised_left,right,power_right,raised_right = laws[0]
    if {left,right}!=reactants:
        return None

    try:
        ratio = number(b_initial[0])
        powers = {left:number(power_left or raised_left or '1'), right:number(power_right or raised_right or '1')}
        if ratio<=0 or not all(0<value<=20 for value in powers.values()):
            return None
        ordered = [a,b,*[item for item in reaction if item not in reactants]]
        params = {'nu':','.join(str(reaction[item]) for item in ordered),
                  'y':f'{1/(1+ratio):.17g},{ratio/(1+ratio):.17g}'+',0'*(len(ordered)-2)}
        _,_,_,stoich_values = gas_feed(params)
        expansion = stoich_values['epsilon']
        normalized_b = reaction[b]/reaction[a]
        order = powers[a]+powers[b]
        x = number(targets[0][0])/(100 if targets[0][1] else 1) if targets else None
        if x is not None and not 0<=x<=1:
            return None
    except (ValueError,ArithmeticError):
        return None

    v_pressure = '1' if expansion==0 else f'1{expansion:+.12g}X'.replace('-','−')
    power_a,power_b = powers[a],powers[b]
    a,b = a.upper(),b.upper()
    b_use = '' if normalized_b==1 else f'{normalized_b:.12g}'
    b_amount = f'{ratio:.12g}−{b_use}X'
    def power(literal,p):
        if p==0:
            return '1'
        return literal if p==1 else f'{literal}^({p:.12g})'

    a_term,b_term = power('(1−X)',power_a),power(f'({b_amount})',power_b)
    volume = '·'+power('v',1-order) if order!=1 else ''
    c0_term = '·'+power(f'C_{a}0',order-1) if order!=1 else ''
    result = (f'取初始 {a} 的摩尔数 N_{a}0 为基准，N_{a}/N_{a}0=1−X，N_{b}/N_{a}0={b_amount}。'
              f'总摩尔数比 N_T/N_T0=1+εX，ε=y_{a}0Σν_i/|ν_{a}|={expansion:.12g}，'
              f'等温恒压 V/V₀={v_pressure}；刚性恒容 V/V₀=1。'
              f'记 v=V/V₀，则 C_{a}=C_{a}0(1−X)/v，C_{b}=C_{a}0({b_amount})/v。'
              f'因为 N_{a}0 dX/dt=V(−r_{a})，所以 dX/dt=k{c0_term}·{a_term}·{b_term}{volume}。'
              '两工况用相同初始浓度、温度和 k 时，同一可达且速率非零的 X 上，恒压与恒容的速率比为 v_恒压^(1−总级数)。')
    if x is None:
        return result
    if x>stoich_values['x_max'] and not math.isclose(x,stoich_values['x_max'],abs_tol=1e-12):
        return result+f'指定 X={x:.10g} 超出投料所能达到的 {stoich_values["x_max"]:.10g}。'
    if math.isclose(x,stoich_values['x_max'],abs_tol=1e-12,rel_tol=0):
        return result+'两工况在该耗尽点都为零，不能把 0/0 作为有限速率比。'
    v = 1+expansion*x
    try:
        ratio_at_x = v**(1-order)
        if not math.isfinite(ratio_at_x):
            return result
    except (ValueError,ArithmeticError):
        return result
    return result+f'代入 X={x:.10g}，v_恒压={v:.12g}，速率比={ratio_at_x:.10g}。'


def batch_pressure_proof(q):
    if not ('理想气体' in q and '恒容' in q and '间歇' in q and '总压' in q
            and '不可逆' in q and re.search(r'恒温|等温',q) and re.search(r'一级|一阶',q)
            and re.search(r'推导|写出|关系式',q)
            and not re.search(r'非恒|非等温|非一级|(?<!不)可逆|变温|绝热|变容|同时进料|副反应|平行|气液|凝结|求数值',q)
            and not re.search(r'(?<![a-z0-9_])(?:k|t|p_?[at]?_?0)\s*=\s*[+\-.\d]',q)):
        return None
    route=re.search(r'(?<![a-z0-9.+])(?:(\d+(?:\.\d+)?)\s*)?a\s*'+ARROW
                    +r'\s*(?:(\d+(?:\.\d+)?)\s*)?([a-z])(?![a-z0-9.]|\s*\+)',q)
    if not route or route[3]=='a' or len(re.findall(ARROW,q))!=1 or q[:route.start()].rstrip().endswith('+'):
        return None
    a,p=number(route[1] or '1'),number(route[2] or '1')
    require(a>0 and p>0,'反应两侧的计量系数须为正。')
    delta=(p-a)/a
    lines=[f'按每摩尔 A 的气相计量变化 δ_A = {delta:.10g}。在同温同容下，'
           '理想气体总压与总摩尔量成正比，P_T=P_T0+δ_A P_A0 X。',
           '一级物料衡算给 X=1−exp(−kt)，令完全转化时 P∞=P_T0+δ_A P_A0，则 '
           'P_T(t)=P∞−(P∞−P_T0)exp(−kt)，dP_T/dt=k(P∞−P_T)。（k 的单位为时间⁻¹）']
    if only_a(q) or re.search(r'初始(?:为|是)?纯\s*a|初始纯\s*a',q):
        lines.append(f'初始纯 A 有 P_A0=P_T0，因此 P∞={p/a:.10g}P_T0。')
    if delta==0:
        lines.append('δ_A=0 时总压恒定，不能用总压时间曲线反推 k。')
    return '\n'.join([*lines,'依据 [R-BATCHPRESSURE]。'])


def series_operating_points(q):
    """Compare the intermediate from independent runs of one steady CSTR."""
    if not (re.search(r'全混釜|cstr', q) and '稳态' in q and only_a(q)
            and re.search(r'恒密度|等密度|恒体积流量', q) and re.search(r'等温|恒温', q)
            and '不可逆' in q and '一级' in q and re.search(r'哪个|比较|哪种', q)
            and not re.search(r'非等温|非稳态|变密度|变容|回流|两台|多釜|间歇|平推|(?<!不)可逆|'
                              r'不同进料|进料不同|不同入口|不同温度|进料浓度|入口浓度|副反应|选择性|热量|最大值', q)):
        return None
    scheme = re.search(r'(?<![a-z\d+])a\s*'+ARROW+r'\s*([a-z])\s*'+ARROW+r'\s*([a-z])(?![a-z\d+])', q)
    if not scheme or len(set(('a', *scheme.groups()))) != 3 or len(re.findall(ARROW, q)) != 2:
        return None
    mid = scheme[1]
    if not re.search(r'(?:出口|中间产物)\s*'+mid+r'\s*(?:的)?浓度', q):
        return None
    # Retain the unit on each separate constant, or one unit for a chained equality.
    value = r'('+NUMBER+r')(?:\s*/\s*('+NUMBER+r'))?\s*'
    per_time = TIME+r'\s*\^?\s*\(?-1\)?'+CLAUSE_END
    if any(len(re.findall(r'(?<![a-z\d])k_?'+i+r'\s*=',q)) != 1 for i in ('1','2')):
        return None
    equal = re.search(r'(?<![a-z\d])k_?1\s*=\s*k_?2\s*=\s*'+value+per_time, q)
    matches = [equal, equal] if equal else [re.search(r'(?<![a-z\d])k_?'+i+r'\s*=\s*'+value+per_time,q)
                                           for i in ('1','2')]
    if not all(matches):
        return None
    rates = []
    for match in matches:
        denominator = number(match[2] or '1')
        require(denominator > 0, '速率常数的分母必须为正。')
        rates.append(number(match[1])/denominator*60/TIME_IN_SECONDS[match[3]])
    points = re.findall(r'(?:操作|工况)\s*([甲乙丙丁戊己]|[1-9])\s*(?:的)?空时\s*(?:为|=)?\s*('+NUMBER+r')\s*'+TIME+CLAUSE_END, q)
    if len(points)<2 or len(points)!=q.count('空时') or len({name for name,_,_ in points}) != len(points):
        return None
    species = mid.upper()
    lines = [f'取相同入口 A 浓度 C_A0，入口无 {species}。由单釜稳态衡算，'
             f'C_A0−C_A=τk₁C_A，C_{species}=τ(k₁C_A−k₂C_{species})。',
             f'消去 C_A 得 C_{species}/C_A0=k₁τ/[(1+k₁τ)(1+k₂τ)]。']
    values = {}
    for name, t, unit in points:
        minutes = number(t)*TIME_IN_SECONDS[unit]/60
        data = dict(model='cstr', c0='1', k1=str(rates[0]), k2=str(rates[1]), t=str(minutes))
        values[name] = series_reactions(data).values['yield_p']
        lines.append(f'工况{name}（τ={minutes:.10g} min） C_{species}/C_A0 = {values[name]:.10g}')
    highest = max(values.values())
    leaders = [name for name,y in values.items() if math.isclose(y,highest,rel_tol=1e-12)]
    lines.append('各工况出口浓度在数值精度内相同。' if len(leaders)==len(points)
                 else f'工况{"、".join(leaders)}的出口 {species} 浓度最高。')
    return '\n'.join([*lines,'依据 [R-SERIES]。'])


def parallel_rate_scaling(q):
    """Uniform positive scaling of both parallel rates at every conversion in a PFR."""
    if not (re.search(r'平推|pfr|活塞流',q) and re.search(r'等温|恒温',q)
            and re.search(r'恒密度|等密度|恒体积流量',q) and '不可逆' in q and '一对一' in q
            and '平行' in q and re.search(r'(?:相同|同一)进料',q)
            and re.search(r'相同\s*a\s*转化率',q) and '累计选择性' in q and '体积' in q
            and re.search(r'已(?:耗|消耗)\s*a',q)
            and not re.search(r'非等温|变密度|回流|全混|(?<!不)可逆|压降|换热|第三|不同进料|不同温度|零转化率',q)):
        return None
    names = re.search(r'生成\s*([a-z])\s*[与和及]\s*([a-z])\s*[,;。]',q)
    laws = re.search(r'(?:生成)?速率(?:分别)?为\s*([^,;。]+?)\s*[与和、]\s*([^,;。]+?)\s*[,;。]',q)
    if not names or len(set(('a',*names.groups())))!=3 or not laws:
        return None
    power = r'(?:\^?(?:'+NUMBER+r'|\('+NUMBER+r'\)))?'
    for i, law in enumerate(laws.groups(),1):
        if not re.fullmatch(r'k_?'+str(i)+r'\s*[*·]?\s*c_?a'+power,law):
            return None
    changes = re.findall(r'k_?1\s*[与和、]\s*k_?2\s*(?:都|均|同时)(增至|降至|变为|改为|调至)'
                         r'原(?:来|值)的\s*('+NUMBER+r')\s*倍'+CLAUSE_END,q)
    multipliers = re.findall(r'原(?:值|来)的\s*'+NUMBER+r'\s*倍', q)
    if len(changes)!=1 or len(multipliers)!=1 or re.search(r'(?<![a-z\d])k_?[12]\s*=|另有|再将', q):
        return None
    direction, factor = changes[0]
    m = number(factor)
    if m<=0 or (direction=='增至' and m<=1) or (direction=='降至' and m>=1):
        return None
    target,side = [s.upper() for s in names.groups()]
    if not re.search(r'\b'+names[1]+r'\s*(?:累计选择性|对已(?:耗|消耗)\s*a\s*的累计选择性)', q):
        return None
    inverse = 1/m
    require(math.isfinite(inverse) and math.isclose(inverse*m,1), '体积倍率超出数值范围。')
    return (f'设共同倍率 m={m:g}。相同进料、等温恒密度，故在同一 X 下两次运行的 C_A 相同。'
            f'两条支路一对一，A 耗率 R=r_{target}+r_{side}，更换后 R′=mR。\n'
            f'{target} 按已耗 A 的瞬时分率 φ′=m r_{target}/(mR)=φ。固定可达的正转化率 X，'
            '累计选择性 Φ′=(1/X)∫₀ˣφ′(z)dz=Φ。\n'
            '平推流物料衡算给出 V′=F_A0 ∫₀ˣ dz/(mR)=V/m。检验 m(V′/V)=1。\n'
            f'selectivity_ratio = 1\nvolume_ratio = {inverse:.10g}\n依据 [R-PARALLEL]。')


def compare_parallel_proof(q):
    if not ('一对一' in q and re.search(r'恒温|等温',q) and re.search(r'恒密度|等密度|恒体积流量',q)
            and re.search(r'全混|单釜',q) and re.search(r'平推|柱塞流|活塞流',q)
            and re.search(r'进料.{0,5}(?:最终)?转化率(?:均|都)?相同',q)
            and re.search(r'对已(?:耗|消耗)\s*a|以已(?:耗|消耗)\s*a\s*为分母',q)
            and not re.search(r'非等温|变密度|(?<!不)可逆|反应物b|回流|加料|体积大小|求容积|求体积|速率常数随',q)):
        return None
    names=re.search(r'平行生成(?:目的|目标)产物\s*([a-z])\s*(?:或|和|与)副产物\s*([a-z])\s*[,。;]',q)
    laws=re.search(r'生成速率分别(?:为|是)\s*([^。;,]+?)\s*(?:与|和|、)\s*([^。;,]+?)\s*[。;,]',q)
    if not names or not laws or len(set(('a',*names.groups())))!=3:
        return None
    orders=[]
    for branch,law in zip(names.groups(),laws.groups()):
        order=re.fullmatch(r'k_?'+branch+r'\s*[*·]?\s*(√)?\s*c_?a(?:\^?('+NUMBER+r'))?',law)
        if not order or (order[1] and order[2]):
            return None
        orders.append(.5 if order[1] else number(order[2] or '1'))
    target,side=(s.upper() for s in names.groups())
    delta=orders[1]-orders[0]
    if delta>0:
        direction='φ 随 C_A 的降低而升高，出口分率高于沿程平均，故全混釜更高。'
    elif delta<0:
        direction='φ 随 C_A 的降低而降低，沿程平均高于出口分率，故平推流更高。'
    else:
        direction='两分率相同，因为相同级数下 φ 与浓度无关。'
    return (f'按已消耗 A 定义，局部分率 φ=r_{target}/(r_{target}+r_{side})'
            f'=1/[1+(k_{side}/k_{target})C_A^({delta:g})]。\n'
            '在相同进料及正的最终转化率 X 下，全混釜用 φ_out；平推管为 (1/X)∫₀ˣφ(z) dz。'
            + direction+'依据 [R-PARALLEL]。')


def gas_state_natural(q):
    if (not all(w in q for w in ('理想气体','稳态','求'))
            or not re.search(r'单反应|单一反应|只有一个反应',q)
            or not (re.search(r'q\s*/\s*q_?0|体积流量比',q)
                    and re.search(r'c_?a\s*/\s*c_?a_?0|浓度比',q))
            or re.search(r'非理想|副反应|多相|求[^。?!]*(?:容积|管长|空时)',q)):
        return None
    feed = simple_gas_feed(q)
    x = assignment(q,r'x(?:_?a)?',PERCENT)
    tr = assignment(q,r't\s*/\s*t_?0',CLAUSE_END)
    pr = assignment(q,r'p\s*/\s*p_?0',CLAUSE_END)
    if not all((feed,x,tr,pr)):
        return None
    return gas_state(dict(feed,x=as_fraction(x),tr=tr[1],pr=pr[1]))


def gas_natural(q, model):
    if (model=='batch' or not all(w in q for w in ('理想气体','不可逆','一级','稳态'))
            or not (re.search(r'恒温|等温',q) and re.search(r'恒压|等压',q))
            or re.search(r'副反应|多反应|产物进料|级数未知|液相|气液|并行|平行|连串',q)
            or not re.search(r'求[^。?!]*(?:体积|容积|空时)',q)):
        return None
    feed = simple_gas_feed(q)
    if not feed:
        return None
    power = r'\s*=\s*k\s*(?:[·*⋅]\s*)?c_?a'+CLAUSE_END
    consumption = bool(re.search(r'-\s*r_?a'+power,q))
    progress = bool(re.search(r'反应进度速率\s*r'+power,q))
    if consumption==progress:
        return None
    c0 = assignment(q,r'c_?a_?0|c_?0',r'\s*mol\s*/\s*l(?![a-z])')
    flow = inlet_flow(q)
    k = rate_per_minute(q,'k')
    x = assignment(q,r'x(?:_?a)?',PERCENT)
    if not all((c0,flow,k,x)):
        return None
    data = dict(feed,q=flow,c0=c0[1],n='1',k=k,x=as_fraction(x),
                basis='消耗' if consumption else '进度')
    return gas_reactor('气相平推' if model=='pfr' else '气相全混',data)


def series_natural(q, model):
    if not (all(w in q for w in ('不可逆','一级','两步')) and only_a(q)
            and re.search(r'a\s*'+ARROW+r'\s*p\s*'+ARROW+r'\s*s(?![a-z0-9_])',q)
            and len(re.findall(ARROW,q))==2 and re.search(r'求[^。?!]*(?:峰值|最大|最高|最佳空时)',q)):
        return None
    c0 = assignment(q,r'c_?a_?0|c_?0',r'\s*mol\s*/\s*l(?![a-z])')
    k1 = rate_per_minute(q,r'k_?1')
    k2 = rate_per_minute(q,r'k_?2')
    if not all((c0,k1,k2)) or assignment(q,r't|τ') or re.search(r'给定空时|再反应|原已有|初始已有',q):
        return None
    return series_reactions(dict(model=model,c0=c0[1],k1=k1,k2=k2,peak='1'))


def parallel_natural(q, model):
    if (not all(w in q for w in ('不可逆','平行','一对一')) or not only_a(q)
            or not re.search(r'mol\s*/\s*\(l\s*[·*⋅]\s*min\)',q)
            or not re.search(r'求[^。?!]*(?:收率|选择性|出口浓度|生成浓度)',q)
            or re.search(r'比较|最佳|最优|最高|最大|串联|串联后|累计转化率待求|表面',q)):
        return None
    branches = re.findall(r'(?<![a-z0-9_.+])a\s*'+ARROW+r'\s*([a-z])(?![a-z0-9_]|\s*\+)',q)
    if len(branches)<2 or len(set(branches))!=len(re.findall(ARROW,q)) or 'a' in branches:
        return None
    name = re.search(r'(?:目标产物|目的产物)\s*(?:为|是|=)?\s*([a-z])(?![a-z0-9_])',q)
    if not name or name[1] not in branches:
        return None
    c0 = assignment(q,r'c_?a_?0|c_?0',r'\s*mol\s*/\s*l(?![a-z])')
    x = assignment(q,r'x(?:_?a)?',PERCENT)
    if not (c0 and x):
        return None
    k,n = [],[]
    for branch in branches:
        label = r'(?<![a-z0-9_])r_?'+branch+r'\s*=\s*'
        law = re.findall(label+r'(?:('+NUMBER+r')\s*(?:[·*⋅]\s*)?)?c_?a'
                         +r'(?:\s*\^\s*('+NUMBER+r'))?'+CLAUSE_END,q)
        zero = assignment(q,r'r_?'+branch,CLAUSE_END)
        if len(law)==1 and not zero:
            k.append(law[0][0] or '1')
            n.append(law[0][1] or '1')
        elif not law and zero:
            k.append(zero[1])
            n.append('0')
        else:
            return None
    data = dict(model=model,c0=c0[1],x=as_fraction(x),k=','.join(k),n=','.join(n),
                target=str(branches.index(name[1])+1))
    flow = inlet_flow(q)
    if model!='batch' and flow:
        data['q'] = flow
    return parallel_reactions(data)


def common_flow_fit(q):
    if not (re.search(r'恒定体积流量|恒体积流量|体积流量恒定',q)
            and not re.search(r'变体积|发生膨胀|温度随|入口已有产物|气体收缩',q)):
        return None
    volume=re.search(r'(?:用|采用|体积为)\s*('+NUMBER+r')\s*(l|m\^?3)\s*(?:的)?\s*稳态全混',q)
    flow=re.search(r'各次实验(?:的流量)?(?:均|都)为\s*('+NUMBER+r')\s*(l|m\^?3)\s*/\s*'+TIME+r'(?![a-z])',q)
    if not volume or not flow:
        return None
    series=r'('+NUMBER+r'(?:\s*[,、]\s*'+NUMBER+r')+)'
    columns=re.findall(r'(出口|入口|进口)浓度(?:分别)?为\s*'+series+r'\s*(mmol/l|mol/l)(?![a-z0-9/])',q)
    if len(columns)!=2 or sum(name=='出口' for name,_,_ in columns)!=1:
        return None
    outlet_unit=next(unit for name,_,unit in columns if name=='出口')
    lists={}
    for name,values,unit in columns:
        multiplier=1 if unit==outlet_unit else (.001 if unit=='mmol/l' else 1000)
        lists['cout' if name=='出口' else 'cin']=[str(number(v)*multiplier) for v in re.split(r'[,、]',values)]
    from 优化与拟合 import fit_tank
    volume_l=number(volume[1])*(1 if volume[2]=='l' else 1000)
    flow_lmin=number(flow[1])*(1 if flow[2]=='l' else 1000)*60/TIME_IN_SECONDS[flow[3]]
    return fit_tank(dict(q=','.join([str(flow_lmin)]*len(lists['cout'])),v=str(volume_l),unit=outlet_unit,
                         cin=','.join(lists['cin']),cout=','.join(lists['cout']))).report()


def tabulated_cstr_question(q):
    if not (all(word in q for word in ('稳态','全混','幂律')) and not re.search(
            r'非稳态|非等温|不同温度|变温|压降|变体积|变密度|循环|多釜|不同体积',q)):
        return None
    header=re.search(r'\(\s*(?:进口|入口)流量\s*l/min\s*,\s*(?:进口|入口)浓度\s*'
                     r'(mmol/l|mol/l)\s*,\s*出口浓度\s*\1\s*\)',q)
    volume=re.search(r'(?:有效体积|体积)\s*(?:为|=)?\s*('+NUMBER+r')\s*l(?![a-z/])',q)
    if not header:
        return common_flow_fit(q)
    if not volume:
        return None
    # Consume the complete table sentence, so an incomplete middle or final row cannot disappear.
    segment=re.split(r'[。;；]',q[header.end():],maxsplit=1)[0].strip()
    segment=re.sub(r'^(?:分别)?(?:为|是|[:=])\s*','',segment)
    row=r'\(\s*('+NUMBER+r')\s*,\s*('+NUMBER+r')\s*,\s*('+NUMBER+r')\s*\)'
    if not re.fullmatch(row+r'(?:\s*[,、]\s*'+row+r')+',segment):
        return None
    from 优化与拟合 import fit_tank
    cols=zip(*re.findall(row,segment))
    inputs={name:','.join(col) for name,col in zip(('q','cin','cout'),cols)}
    return fit_tank(dict(inputs,v=volume[1],unit=header[1])).report()


def parallel_peak_question(q):
    if not (re.search(r'等温液相|恒温液相',q) and re.search(r'纯\s*a',q)
            and '一对一' in q and '最大' in q and re.search(r'平推|活塞流|柱塞流',q)
            and re.search(r'全混',q) and re.search(r'分别(?:求|推导)',q)
            and not re.search(r'非等温|加料|变密度|回流|(?<!不)可逆|串联|温度变化|预转化',q)):
        return None
    names=re.search(r'平行生成\s*([a-z](?:\s*[、,]\s*[a-z])+)(?=\s*[,;。])',q)
    target=re.search(r'产物\s*([a-z])\s*的最大(?:出口)?浓度',q)
    rates=re.search(r'生成速率分别为\s*([^。;]+?)\s*,\s*按\s*'
                    r'(mol/\(l[·*]min\)|kmol/\(m\^?3[·*]min\))\s*计',q)
    c0=assignment(q,r'c_?a_?0',r'\s*(mol/l|kmol/m\^?3)(?![a-z\d])')
    if not all((names,target,rates,c0)):
        return None
    branches=re.split(r'\s*[、,]\s*',names[1])
    laws=re.split(r'\s*[、,]\s*',rates[1])
    if len(branches)!=len(laws) or len(set(branches))!=len(branches) or target[1] not in branches:
        return None
    ks,ns=[],[]
    for law in laws:
        m=re.fullmatch(r'(?:('+NUMBER+r')\s*[*·]?\s*)?c_?a(?:\^?('+NUMBER+r'))?',law)
        if m:
            ks.append(m[1] or '1')
            ns.append(m[2] or '1')
        elif re.fullmatch(NUMBER,law):
            ks.append(law)
            ns.append('0')
        else:
            return None
    p=dict(k=','.join(ks),n=','.join(ns),c0=c0[1],target=str(branches.index(target[1])+1),peak='1')
    return '\n\n'.join(label+'\n'+parallel_reactions(dict(p,model=model)).report() for label,model in
                       (('平推流','pfr'),('全混釜','cstr')))


def reaction_question(question):
    """Only route natural questions with explicit conditions, rate law and units."""
    q = unicodedata.normalize('NFKC',question).lower().replace('−','-')
    try:
        fitted = (series_operating_points(q) or parallel_rate_scaling(q) or tabulated_cstr_question(q) or parallel_peak_question(q) or series_tracer_question(q)
                  or series_peak_proof(q) or gas_fraction_question(q) or batch_pressure_proof(q)
                  or local_gas_prose(q) or compare_parallel_proof(q))
        if fitted:
            return fitted.report() if isinstance(fitted,Solution) else fitted
        state = gas_state_natural(q)
        if state:
            return state.report()
    except (ValueError,ArithmeticError) as error:
        return '暂不能求得可靠数值。'+str(error)
    acceptable = re.sub(r'无(?:循环|回流|副反应)', '', q)
    if (not re.search(r'恒温|等温',q)
            or re.search(r'非等温|非恒|不恒|压降|回流|再循环|变热|两台|多台|两釜|多釜|多段|'
                         r'三段|改为|变为|还给|另外一问',acceptable)):
        return None
    models = [name for name,pattern in (
        ('batch',r'间歇'),('pfr',r'平推|柱塞|pfr'),('cstr',r'全混|cstr'),
    ) if re.search(pattern,q)]
    if len(models)!=1:
        return None
    model = models[0]
    try:
        result = gas_natural(q,model)
        constant = ('恒容' in q if model=='batch' else
                    bool(re.search(r'恒密度|等密度|恒体积流量|体积流量恒定',q)) and '稳态' in q)
        if not result and constant and not re.search(r'变密度|变容|变体积|多相|初始已有|进料已有',q):
            result = series_natural(q,model) or parallel_natural(q,model)
        return result.report() if result else None
    except (ValueError,ArithmeticError) as error:
        return '暂不能求得可靠数值。'+str(error)
