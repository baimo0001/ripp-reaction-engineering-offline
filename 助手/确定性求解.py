"""Local reactor balances. Each route has explicit conditions, unit conventions and checks."""

from dataclasses import dataclass
from fractions import Fraction
import math
import re
import shlex
import unicodedata

from 数值工具 import NUMBER, TIME, TIME_IN_SECONDS


TIME_VALUE_UNIT = r'\s*'+TIME+r'(?![a-z0-9^/\-])'
INVERSE_TIME_UNIT = r'\s*'+TIME+r'\s*\^?\s*\(?-1\)?(?![.a-z0-9/^])'


@dataclass
class Solution:
    values: dict
    explanation: str
    source: str
    precision: int = 10

    def __post_init__(self):
        if not all(math.isfinite(value) for value in self.values.values()):
            raise ValueError('结果超出正常数值范围，请检查输入量级和单位。')

    def report(self):
        units = {'t': ' min', 'tau': ' min', 'v': ' L', 'ca': ' mol/L',
                 'v_pfr': ' L', 'v_cstr': ' L', 'stage_v': ' L', 'tau_pfr': ' min', 'tau_cstr': ' min',
                 'first_arrival': ' min', 'e_t': ' min⁻¹',
                 'trace': ' min⁻¹', 'determinant': ' min⁻²', 'ea_kj_mol': ' kJ/mol',
                 'mean': '（与输入 t 同单位）', 'variance': '（输入 t 的单位平方）',
                 'gradient': ' Pa/m', 'area': '（浓度单位×时间单位）',
                 'tracer_mean': ' min', 'tracer_variance': ' min²', 'stage_tau': ' min',
                 'single_heat_kw': ' kW', 'heat_kw': ' kW', 'tau_1': ' min', 'tau_2': ' min',
                 'temperature': ' K', 'temperature_required': ' K', 'energy_residual': ' K',
                 'heat_over_capacity': ' K', 'w': ' kg', 'du': ' J/mol A',
                 'pa': ' kPa', 'r_out': ' mol/(L·min)', 'fa_in': ' mol/min', 'length': ' m',
                 'cp': ' mol/L', 'cs': ' mol/L', 'product': ' mol/L'}
        lines = [f'{key} = {value:.{self.precision}g}{units.get(key, " K" if key.startswith("temp_") else "")}'
                 for key, value in self.values.items()]
        return '\n'.join([*lines, self.explanation, f'依据 {self.source}'])


def require(condition, explanation):
    if not condition:
        raise ValueError(explanation)


def number(text):
    if not re.fullmatch(NUMBER, text, re.I):
        raise ValueError(f'请用带小数点或科学计数法的数字，无法识别 {text}。')
    value = float(text)
    require(math.isfinite(value), '必须使用有限的数值。')
    return value


def fields(data, required, optional=''):
    needed, extra = set(required.split()), set(optional.split())
    missing = needed - data.keys()
    unknown = data.keys() - (needed | extra)
    if missing or unknown:
        details = []
        if missing:
            details.append('缺少 ' + '、'.join(sorted(missing)))
        if unknown:
            details.append('不能识别 ' + '、'.join(sorted(unknown)))
        raise ValueError('。'.join(details) + '。')
    return {key: number(value) for key, value in data.items()}


def homogeneous(mode, params):
    type_data = 'n k c0' if mode == '间歇' else 'n k c0 q x'
    p = fields(params, type_data, 'x t' if mode == '间歇' else '')
    n, k, c0 = p['n'], p['k'], p['c0']
    require(k > 0 and c0 > 0, 'k 和进料浓度 c0 必须为正。')
    conditions = '等温、恒容或恒密度、单一不可逆幂律 −r_A=k C_A^n，入口无预转化。'
    units = 'C 用 mol/L，t 用 min，q 用 L/min，k 的单位为 (L/mol)^(n−1)/min。'
    scaling = k*c0**(n-1)
    require(scaling > 0 and math.isfinite(scaling), 'k C₀^(n−1) 超出可计算范围。')
    power = n-1
    if mode == '间歇':
        require(('x' in p) != ('t' in p), '间歇题只填一个 x 或 t。')
    if 't' in p:
        t = p['t']
        require(t >= 0, '反应时间 t 必须非负。')
        z = scaling*t
        argument = power*z
        if argument <= -1:
            x, ratio = 1.0, 0.0
            text = '按给定速率式已达到数学耗尽时间，耗尽后取 X=1。'
        else:
            log_ratio = -z if power == 0 else -math.log1p(argument)/power
            x, ratio = -math.expm1(log_ratio), math.exp(log_ratio)
            text = '用积分式 C_A/C₀=exp(−kt)（n=1）或 [1+(n−1)kC₀^(n−1)t]^(−1/(n−1))。'
        require(0 <= x <= 1, '反算转化率不在物理范围内。')
        return Solution({'x': x, 'ca': c0*ratio}, conditions + units + text,
                        '反应工程3.1.pdf PDF 第 5–8 页')
    x = p['x']
    require(0 <= x < 1, '本解要求转化率 0≤x<1。')
    if mode == '全混釜':
        require(p['q'] > 0, '入口体积流量 q 必须为正。')
        exit_rate = k*(c0*(1-x))**n
        v = p['q']*c0*x/exit_rate
        require(math.isclose(v*exit_rate, p['q']*c0*x, rel_tol=1e-11),
                '出口速率与 A 物料衡算未闭合。')
        return Solution({'v': v, 'ca': c0*(1-x)}, conditions + units +
                        '稳态全混取出口速率，V=q C₀ X/[k(C₀(1−X))^n]，已回代 V(−r_A,out)=q C₀ X。',
                        '[V3.1-22] 反应工程3.1.pdf PDF 第 20–23 页')
    log_part = -math.log1p(-x)
    time = (log_part if power == 0 else math.expm1(power*log_part)/power)/scaling
    formula = '按 C_A 从 C₀(1−X) 到 C₀ 对 1/(kC_A^n) 积分，得到时间或空时。'
    if mode == '间歇':
        return Solution({'t': time}, conditions + units + formula,
                        '反应工程3.1.pdf PDF 第 5–9 页')
    require(p['q'] > 0, '入口体积流量 q 必须为正。')
    return Solution({'v': p['q']*time, 'tau': time}, conditions + units +
                    '稳态平推流无轴向返混。' + formula + '有效体积 V=qτ。',
                    '反应工程3.1.pdf PDF 第 12–14 页')


def gas(params):
    p = fields(params, 'a p y', 'x')
    rea, prod, inlet = p['a'], p['p'], p['y']
    require(rea > 0 and prod > 0 and 0 < inlet <= 1,
            '计量系数 a、p 必须为正，入口 A 摩尔分数须满足 0<y≤1。')
    delta = (prod-rea)/rea
    epsilon = inlet*delta
    values = {'delta': delta, 'epsilon': epsilon}
    factor = '1' if epsilon == 0 else f'(1{epsilon:+.10g}X)'
    if 'x' in p:
        x = p['x']
        require(0 <= x <= 1, '转化率须满足 0≤x≤1。')
        # Reconstruct the three partial mole counts on a basis of 1 mol inlet mixture.
        a_left = inlet*(1-x)
        total = math.fsum((a_left, 1-inlet, (prod/rea)*inlet*x))
        require(total > 0 and math.isclose(total, 1+epsilon*x, rel_tol=1e-11, abs_tol=1e-15),
                '总摩尔量检查未通过。')
        values['ratio'] = a_left/(total*inlet)
    return Solution(values, '理想气体、同温同压、单反应 aA→pP，按 A 的消耗定义 X。'
                    f'每消耗 1 mol A，气相总摩尔数变化 δ=(p−a)/a；ε=y_A0δ。'
                    f'由总摩尔衡算 F_T/F_T0=1+εX，C_A/C_A0=(1−X)/{factor}。',
                    '[R-GAS] 反应工程2.1.pdf PDF 第 29–30 页')


def gas_feed(params):
    require({'nu','y'} <= params.keys(), '气相计量需要 nu 和 y。')
    nu, y = ([number(value) for value in params[key].split(',')] for key in ('nu','y'))
    require(len(nu)==len(y) and len(y)>=2, '系数与摩尔分数个数须相同。')
    require(nu[0]<0 and any(v>0 for v in nu), 'A 放第一列且系数须为负，并至少有一种气相产物。')
    total_in = math.fsum(y)
    require(all(0<=v<=1 for v in y) and y[0]>0 and total_in<=1+1e-12,
            '摩尔分数须非负、合计不大于 1，且 A 的入口摩尔分数须为正。')
    limit = min(fraction/(-coefficient) for fraction,coefficient in zip(y,nu) if coefficient<0)
    x_max = min(1.0, limit*((-nu[0])/y[0]))
    delta=math.fsum(nu)/(-nu[0])
    epsilon=y[0]*delta
    return nu, y, total_in, {'x_max':x_max,'delta':delta,'epsilon':epsilon}


def stoichiometry(params):
    require({'nu','y'} <= params.keys() <= {'nu','y','x'},
            '计量需要 nu=各气体的有符号计量系数、y=对应的入口摩尔分数，可加 x=目标 A 转化率。')
    nu, y, total_in, values = gas_feed(params)
    if 'x' in params:
        x=number(params['x'])
        require(0<=x<=values['x_max'], '目标转化率超出至少一种反应物供给，或为负。')
        extent=x*y[0]/(-nu[0])
        trial=[fraction+coefficient*extent for fraction,coefficient in zip(y,nu)]
        moles_out=math.fsum(trial)+(1-total_in)
        require(min(trial)>=-1e-12 and moles_out>0 and math.isclose(moles_out,1+values['epsilon']*x,rel_tol=1e-11),
                '反应进度、分项摩尔量或总计量校核未通过。')
        values['ratio']=(1-x)/moles_out
    return Solution(values,'理想气体、同温同压、单一反应，A 放在第一列。以 1 mol 入口混合气为基准，'
                    '负系数为反应物、正系数为产物，剩余摩尔分数按惰性计。'
                    'ξ_max=min(y_i/|ν_i|) 只在反应物中取最小，X_A,max=ξ_max|ν_A|/y_A。'
                    'δ_A=Σν_i/|ν_A|，ε_A=y_Aδ_A，C_A/C_A0=(1−X_A)/(1+ε_AX_A)。',
                    '[R-GAS] 反应工程2.1.pdf PDF 第 29–30 页')


def sphere(params):
    phi = fields(params, 'phi')['phi']
    require(phi >= 0, '球形颗粒的 Thiele 模数必须非负。')
    if phi < 0.001:
        phi2 = phi*phi
        eta = 1-phi2/15+2*phi2*phi2/315
    else:
        eta = (3/phi)*(1/math.tanh(phi)-1/phi)
    require(0 < eta <= 1, '有效因子不在物理范围内。')
    return Solution({'eta': eta}, '球形颗粒、恒定有效扩散系数、等温一级。'
                    'φ 使用颗粒半径，η=(3/φ)(coth φ−1/φ)，φ→0 时 η→1。',
                    '[V7.1-17] 反应工程7.1.pdf PDF 第 16–18 页')


def flow_model(mode, params):
    keys = 'n da' if mode == '多釜' else 'pe da'
    p = fields(params, keys)
    da = p['da']
    require(da >= 0, 'Da=kτ 必须非负，k 与 τ 使用相容的时间单位。')
    if mode == '多釜':
        n = p['n']
        require(n >= 1 and n.is_integer(), '串联级数 n 必须是正整数。')
        x = -math.expm1(-n*math.log1p(da/n))
        note = '等容全混釜串联、等温等密度一级，X=1−(1+Da/n)^(-n)，τ 为串联系统总空时。'
        return Solution({'x': x}, note, '[V4.2-16] 反应工程4.2.pdf PDF 第 15–17 页')
    pe = p['pe']
    require(pe > 0, 'Pe=uL/E_z 必须为正。')
    alpha = math.sqrt(1+4*(da/pe))
    require(math.isfinite(alpha), 'Pe 或 Da 的量级使计算超出范围。')
    log_unconverted = -da*(2/(1+alpha))
    conditions = '等温等密度轴向扩散、不可逆一级、Da=kτ。'
    if mode == '闭式':
        correction = (alpha-1)/4*((alpha-1)/alpha)*(-math.expm1(-alpha*pe))
        log_unconverted -= math.log1p(correction)
        conditions += ('入口通量连续，出口浓度梯度为零。'
                       'α=√(1+4Da/Pe)，C_out/C_in=4α exp[(1−α)Pe/2]/[(1+α)²−(1−α)²exp(−αPe)]。')
    else:
        conditions += '入口浓度固定、下游有界，取衰减根，C_out/C_in=exp[(1−√(1+4Da/Pe))Pe/2]。'
    x = -math.expm1(log_unconverted)
    require(0 <= x <= 1, '转化率不在物理范围内。')
    return Solution({'x': x}, conditions + 'X=1−C_out/C_in。',
                    '[V4.2-27] 反应工程4.2.pdf PDF 第 26–27 页')


def tracer(mode, params):
    ordinate = 'c' if mode == '脉冲' else 'f'
    require(set(params) == {'t', ordinate}, f'此解需要 t=逗号分隔的时间序列和 {ordinate}=对应数列。')
    t, y = ([number(value) for value in params[key].split(',')] for key in ('t', ordinate))
    require(len(t) == len(y) and len(t) >= 2 and t[0] >= 0 and all(b > a for a, b in zip(t, t[1:])),
            '两列长度要相同，至少两点，时间非负且严格递增。')
    intervals = list(zip(t, t[1:], y, y[1:]))
    if mode == '阶跃':
        require(y[0] == 0 and y[-1] == 1, 'F 序列须从 0 到 1。未捕获的尾部会改变矩，需补充数据。')
        require(all(right >= left for _, _, left, right in intervals), '阶跃累计分布 F 必须单调不减。')
        mean = math.fsum((b+a)/2*(right-left) for a, b, left, right in intervals)
        variance = math.fsum((right-left)*(((b-a)**2)/12+((a+b)/2-mean)**2)
                             for a, b, left, right in intervals)
        values = {'mean': mean, 'variance': variance}
        explanation = '输入为已归一的阶跃累计分布 F。节点之间线性插值，每区间质量 ΔF，区间内均匀，按质量加权算均值和方差。'
    else:
        require(all(c >= 0 for c in y), '脉冲示踪浓度须先扣除背景并保持非负。')
        require(y[0] == 0 and y[-1] == 0, '表的首尾浓度须回到基线。缺失的脉冲首部或尾部会改变归一和矩。')

        def moment(order, center=0):
            return math.fsum((b-a)*math.fsum(
                math.comb(order,j)*(a-center)**(order-j)*(b-a)**j*
                (left/((j+1)*(j+2))+right/(j+2))
                for j in range(order+1)) for a,b,left,right in intervals)

        area = moment(0)
        require(area > 0, '示踪浓度曲线面积须为正才能归一化。')
        mean = moment(1)/area
        variance = moment(2, mean)/area
        values = {'area': area, 'mean': mean, 'variance': variance}
        explanation = ('恒定流量的脉冲示踪。按节点间浓度线性插值，对 C、tC、(t−均值)²C 的分段多项式积分。'
                       '矩除以浓度面积，E(t)=C(t)/面积。若题目规定对 tC 或 t²C 直接用梯形，则按该指定口径计算。')
    require(t[0] <= mean <= t[-1] and variance >= 0, '停留时间矩未通过物理范围检查。')
    return Solution(values, explanation, '[V4.1-13] 反应工程4.1.pdf PDF 第 13–16 页')


def ergun_coefficients(mu, rho, diameter, void):
    """Coefficients of the linear and quadratic terms in the Ergun pressure gradient."""
    solid = 1-void
    return (150*mu*solid**2/(diameter**2*void**3),
            1.75*rho*solid/(diameter*void**3))


def pressure_drop(params):
    p = fields(params, 'mu rho d e u')
    mu, rho, d, e, u = [p[key] for key in ('mu','rho','d','e','u')]
    require(mu > 0 and rho > 0 and d > 0 and 0 < e < 1 and u >= 0,
            '黏度、密度、粒径为正，空隙率 0<e<1，空塔气速不小于 0。')
    a,b = ergun_coefficients(mu,rho,d,e)
    visc,inertia = a*u,b*u*u
    return Solution({'gradient': visc+inertia},
                    'Ergun 关联式，d 为颗粒比表面当量直径，u 为空塔气速。'
                    f'黏性项 {visc:.8g} Pa/m，惯性项 {inertia:.8g} Pa/m。'
                    '输入采用 Pa·s、kg/m³、m 和 m/s。可压缩气体的全床压降须沿程更新。',
                    '[V9.1-10] 反应工程9.1.pdf PDF 第 10 页')


def solve(command):
    normalized = unicodedata.normalize('NFKC', command.strip()).replace('−','-')
    args = shlex.split(normalized)
    require(bool(args), '题型可选 间歇、平推流、全混釜、气相、计量、球形、闭式、开式、多釜、脉冲、阶跃、压降。')
    mode, *values = args
    params = {}
    for word in values:
        key, sep, value = word.partition('=')
        key = key.lower()
        require(sep and key and value, '请按 参数=数值 输入，参数之间用空格，表内用逗号。')
        require(key not in params, f'参数 {key} 重复，请保留一个值。')
        params[key] = value
    if mode in ('间歇','平推流','全混釜'):
        return homogeneous(mode, params)
    if mode in ('闭式','开式','多釜'):
        return flow_model(mode, params)
    if mode == '支路示踪':
        from 示踪与动力学推导 import blend_moments
        return blend_moments(params)
    if mode == '层流示踪':
        from 示踪与动力学推导 import laminar_tracer
        return laminar_tracer(params)
    if mode in ('脉冲','阶跃'):
        return tracer(mode, params)
    route = {'气相':gas, '计量':stoichiometry, '球形':sphere, '压降':pressure_drop}.get(mode)
    if route is not None:
        return route(params)
    if mode in ('最优温度','两釜分配','等容串釜','全混拟合'):
        from 优化与拟合 import optimal_temperature, two_tanks, equal_tank_design, fit_tank
        return {'最优温度':optimal_temperature,'两釜分配':two_tanks,
                '等容串釜':equal_tank_design,'全混拟合':fit_tank}[mode](params)
    if mode in ('气相状态', '气相平推', '气相全混', '平行反应', '连串反应', '连串示踪'):
        from 气相与复合反应 import solve_reactions
        return solve_reactions(mode, params)
    from 进阶校核 import solve_advanced
    return solve_advanced(mode,params)


def gas_question(question):
    q = unicodedata.normalize('NFKC', question).lower().replace('−','-')
    if not (all(word in q for word in ('理想气体','恒温','恒压'))
            and re.search(r'膨胀因子|摩尔膨胀|浓度比|c_?a\s*/\s*c_?a0',q)
            and not re.search(r'非恒|非等温|压降|反应级数|速率|还求|并求|多个反应|副反应|并联|可逆',q)):
        return None
    ratio = re.search(r'(?<![a-z0-9])(?:(\d+(?:\.\d+)?)\s*)?a\s*(?:→|->)\s*(?:(\d+(?:\.\d+)?)\s*)?p(?![a-z0-9]|\s*\+)',q)
    inlet = re.search(r'(?:\by_?a_?0\s*=|入口\s*a\s*(?:的)?摩尔分(?:数|率)\s*[:=为]?)\s*(' + NUMBER + r')\s*(%?)',q)
    if not ratio or not inlet or q[:ratio.start()].rstrip().endswith('+'):
        return None
    remaining = q[:ratio.start()]+q[ratio.end():]
    if ratio.end() < inlet.start():
        remaining = q[:ratio.start()]+q[ratio.end():inlet.start()]+q[inlet.end():]
    elif inlet.end() < ratio.start():
        remaining = q[:inlet.start()]+q[inlet.end():ratio.start()]+q[ratio.end():]
    if re.search(NUMBER, re.sub(r'\b(?:c_?a|y_?a)_?0\b','',remaining)):
        return None
    try:
        y = number(inlet[1])/(100 if inlet[2] else 1)
        return gas({'a':ratio[1] or '1','p':ratio[2] or '1','y': str(y)}).report()
    except ValueError:
        return None


def multicomponent_question(question):
    q = unicodedata.normalize('NFKC', question).lower().replace('−','-')
    if not (all(word in q for word in ('恒温','恒压','理想气体','最大转化率','膨胀因子'))
            and '摩尔分' in q
            and not re.search(r'非恒|非等温|液相|凝结|气液|平衡限制|并行|副反应|可逆|选择性|第.段',q)):
        return None
    term = r'(?:\d+(?:\.\d+)?\s*)?[a-z]'
    side = term + r'(?:\s*\+\s*' + term + ')*'
    reaction=re.search(r'(?<![a-z0-9.])('+side+r')\s*(?:→|->)\s*('+side+r')(?![a-z0-9.]|\s*\+)',q)
    if not reaction or '+' not in reaction[1] or q[:reaction.start()].rstrip().endswith('+'):
        return None

    coefficients={}
    for index, sign in ((1,-1),(2,1)):
        for entry in reaction[index].split('+'):
            match=re.fullmatch(r'\s*(\d+(?:\.\d+)?)?\s*([a-z])\s*',entry)
            if not match or match[2] in coefficients:
                return None
            coefficients[match[2]]=sign*float(match[1] or '1')
    if coefficients.get('a',0)>=0:
        return None
    composition=re.split(r'其余|剩余|问|求|求得',q[reaction.end():],maxsplit=1)[0]
    pattern=r'(?<![a-z0-9_])([a-z])\s*(?:的)?\s*(?:摩尔分(?:数|率))?\s*(?:为|=|:)?\s*('+NUMBER+r')\s*(%?)'
    feed={}
    for match in re.finditer(pattern,composition):
        if match[1] in feed:
            return None
        feed[match[1]]=float(match[2])/(100 if match[3] else 1)
    if any(not 0<=value<=1 for value in feed.values()) or math.fsum(feed.values())>1+1e-12:
        return None
    if any(value<0 and species not in feed for species,value in coefficients.items()):
        return None
    # Require inert remainder to be explicit. A product omitted from the feed list contributes zero.
    if '惰性' not in q and not math.isclose(sum(feed.values()),1,abs_tol=1e-12):
        return None
    ordered=['a',*(code for code in coefficients if code!='a')]
    try:
        return stoichiometry({'nu':','.join(str(coefficients[code]) for code in ordered),
                              'y':','.join(str(feed.get(code,0)) for code in ordered)}).report()
    except (ValueError,ArithmeticError):
        return None


def compare_equal_tanks(q):
    if not ('串联' in q and '全混' in q and '稳态' in q and '不可逆' in q
            and re.search(r'一级|一阶',q) and re.search(r'等温|恒温',q)
            and re.search(r'恒密度|等密度|恒体积流量',q)
            and re.search(r'一台|单台|单釜',q) and re.search(r'比较|改成|改为',q)
            and re.search(r'a\s*(?:的)?转化率',q)
            and not re.search(r'非等温|非恒温|非稳态|非一级|不等|不同|(?<!不)可逆|变密度|'
                              r'各釜温度|多反应|平行|连串反应|→|回流|旁路|加料|选择性|收率|活性|压降|换热|求温度',q)):
        return None
    same_total = (re.search(r'(?:同一|相同)总空时',q) or
                  (re.search(r'(?:同一|相同)总(?:有效)?(?:容积|体积)',q)
                   and re.search(r'(?:同一|相同)(?:恒定)?(?:进料)?(?:体积)?流量',q)))
    counts = re.findall(r'([一二两三四五六七八九十]|\d+)\s*(?:台|个)\s*等(?:体积|容积|容)全混釜',q)
    if not same_total or len(counts)!=1:
        return None
    digits=dict(zip('一二三四五六七八九十',range(1,11)),两=2)
    stages=int(counts[0]) if counts[0].isdigit() else digits[counts[0]]
    if stages<2 or len(re.findall(r'(?<![a-z0-9_])k\s*=',q))!=1:
        return None
    end=r'(?=\s*(?:[,;。；、!?]|$))'
    value=r'(?<![a-z0-9_])k\s*=\s*('+NUMBER+r')\s*'
    per=re.search(value+r'/\s*'+TIME+end,q) or re.search(value+TIME+r'\s*\^?\s*\(?-1\)?'+end,q)
    total=re.findall(r'总空时\s*(?:为|=)?\s*('+NUMBER+r')\s*'+TIME+end,q)
    if not per or len(total)!=1:
        return None
    try:
        k=number(per[1])/TIME_IN_SECONDS[per[2]]
        tau=number(total[0][0])*TIME_IN_SECONDS[total[0][1]]
        require(k>0 and tau>=0, '一级速率常数应为正，总空时应为非负。')
        da=k*tau
        x1=flow_model('多釜',{'da':str(da),'n':'1'}).values['x']
        xn=flow_model('多釜',{'da':str(da),'n':str(stages)}).values['x']
    except (ValueError,ArithmeticError) as error:
        return '暂不能求得可靠数值。'+str(error)
    comparison = '总空时为零，两者转化率相同。' if tau==0 else '由 (1+Da/N)^N>1+Da，串联方案的转化率更高。'
    return (f'相同总空时 τ={tau/60:.10g} min，Da=kτ={da:.10g}。各釜体积相同，N={stages}，每釜空时 τ/N={tau/60/stages:.10g} min。\n'
            '由每釜物料衡算 C_(i−1)−C_i=(kτ/N)C_i，依次相乘，出口剩余分率为 (1+Da/N)^(−N)。'
            '单釜取 N=1，X₁=Da/(1+Da)。\n'
            f'x_single = {x1:.10g}\nx_cascade = {xn:.10g}\n{comparison}依据 [V4.2-16]。')


def compare_first_order_reactors(q):
    """Compare steady single CSTR and PFR for one shared feed and conversion."""
    if not ('稳态' in q and '不可逆' in q and '单一' in q and re.search(r'一级|一阶',q)
            and re.search(r'等温|恒温',q) and re.search(r'恒密度|等密度|恒体积流量',q)
            and re.search(r'全混釜|cstr',q) and re.search(r'平推|活塞流|pfr',q)
            and re.search(r'(?:相同|同一)进料|进料[^。;]{0,16}(?:相同|一致)',q)
            and re.search(r'所需(?:有效)?(?:体积|容积)|(?:比较|求)[^。;]{0,20}(?:体积|容积)',q)
            and not re.search(r'非等温|非恒|非稳态|非一级|不同|不相同|变密度|变容|可压缩|(?<!不)可逆|'
                              r'串联|并联|并行|平行|加料|两台全混|多个全混|回流|压降|扩散|间歇|热量|温升|选择性|'
                              r'副反应|[二三零]级|同一体积|相同体积|相同容积',q)):
        return None
    end=r'(?=\s*(?:[,;。；、!?]|$))'
    k_pattern=r'(?<![a-z0-9_])k\s*=\s*('+NUMBER+r')\s*'
    constants=re.findall(k_pattern+r'(?:/\s*'+TIME+r'|'+TIME+r'\s*\^?\s*\(?-1\)?)'+end,q)
    flows=re.findall(r'(?<![a-z0-9_/])q(?:_?0)?\s*=\s*('+NUMBER+r')\s*(l|m\^?3)\s*/\s*'+TIME+end,q)
    fractions=re.findall(r'(?:(?:目标|指定|相同)?转化率\s*(?:为|达|=)?\s*(?:x(?:_?a)?\s*=\s*)?'
                         r'|(?<![a-z0-9_])x(?:_?a)?\s*=\s*)('+NUMBER+r')\s*(%?)'+end,q)
    if len(constants)!=1 or len(flows)!=1 or len(fractions)!=1:
        return None
    for variable in (r'k',r'q(?:_?0)?',r'x(?:_?a)?'):
        if len(re.findall(r'(?<![a-z0-9_])'+variable+r'\s*=',q))>1:
            return None
    rate,denominator,negative_power=constants[0]
    flow,volume_unit,time_unit=flows[0]
    k=number(rate)*60/TIME_IN_SECONDS[denominator or negative_power]
    liters_per_min=number(flow)*(1 if volume_unit=='l' else 1000)*60/TIME_IN_SECONDS[time_unit]
    figure,percent=fractions[0]
    x=number(figure)/(100 if percent else 1)
    try:
        common=dict(n='1',k=str(k),c0='1',q=str(liters_per_min),x=str(x))
        pfr=homogeneous('平推流',common).values
        cstr=homogeneous('全混釜',common).values
        values=dict(v_pfr=pfr['v'],v_cstr=cstr['v'],tau_pfr=pfr['tau'],tau_cstr=cstr['v']/liters_per_min)
        comparison='零转化率时两者体积相同。' if x==0 else '平推流所需有效体积较小。'
        return Solution(values,
            f'相同入口流量 {liters_per_min:.9g} L/min，k={k:.9g} min⁻¹，X={x:.9g}。'
            '一级速率 kC_A=kC_A0(1−X)，入口浓度在体积式中约去。'
            '平推流按沿程积分 V=q∫₀ˣdz/[k(1−z)]=−q·ln(1−X)/k。'
            '全混釜用出口速率 V=qX/[k(1−X)]。在正转化率时被积函数递增，'
            '全混矩形高为出口值，面积大于平推的积分面积。'+comparison,
            '[V3.1-22] 反应工程3.1.pdf PDF 第 12–14、20–23 页；[V3.3-05]').report()
    except (ArithmeticError,ValueError) as error:
        return '暂不能求得可靠数值。'+str(error)


def volume_trend_proof(q):
    if not ('稳态' in q and '单一' in q and '不可逆' in q
            and re.search(r'恒温|等温',q) and re.search(r'恒密度|等密度|恒体积流量',q)
            and re.search(r'全混釜|cstr',q) and re.search(r'平推|活塞流|pfr',q)
            and re.search(r'(?:相同|同一)入口|(?:相同|同一)进料',q)
            and re.search(r'(?:相同|同一)\s*正?(?:的)?转化率',q)
            and re.search(r'比较[^。]{0,40}(?:体积|容积)',q)
            and not re.search(r'非等温|非稳态|变密度|回流|两台|串联|加料|(?<!不)可逆|具体数值|[qk]\s*=|局部|附近',q)):
        return None
    trend=re.search(r'(?:正?消耗速率|-r_?a)\s*随(?:着)?\s*(?:转化率|x)\s*'
                    r'(?:从零到目标值|从入口到出口|在全区间内|在整个转化范围内)\s*'
                    r'(严格(?:上升|升高|增大|递增|下降|降低|减小|递减)|保持恒定|保持不变)',q)
    if not trend:
        return None
    direction=trend[1]
    if direction.startswith('保持'):
        comparison='f 为常数，矩形面积与积分面积相同，两者有效体积相等。'
    elif re.search(r'上升|升高|增大|递增',direction):
        comparison='消耗速率随 X 严格升高，f 严格降低。对 0≤z<X 有 f(z)>f(X)，所以全混釜体积较小。'
    else:
        comparison='消耗速率随 X 严格降低，f 严格升高。对 0≤z<X 有 f(z)<f(X)，所以平推管体积较小。'
    return ('取相同的 A 入口摩尔流率 F_A0 和正的目标转化率 X。令 f(z)=1/(−r_A(z))，'
            '则 V_CSTR/F_A0=Xf(X)，V_PFR/F_A0=∫₀ˣf(z)dz。'
            '全混用出口速率，平推沿程积分。'+comparison+'依据 [R-RATECOMPARISON]。')


def cstr_volume_derivative(q):
    if not ('全混釜' in q and '稳态' in q and '单一' in q and '隐式求导' in q
            and re.search(r'等温|恒温',q) and re.search(r'恒密度|等密度|恒体积流量',q)
            and re.search(r'\bq\s*和浓度\s*c_?0\s*固定',q)
            and re.search(r"r\(c\)\s*>\s*0\s*(?:且|,|并且)\s*r[′']\(c\)\s*>\s*0",q)
            and re.search(r'体积\s*v|dc\s*/\s*dv',q)
            and not re.search(r'非等温|非稳态|变密度|回流|加料|多釜|串联|流量不固定',q)):
        return None
    return ('由稳态物料衡算 q(C₀−C)=Vr(C)。q、C₀ 固定，C=C(V)，'
            '对 V 求导得 −q·dC/dV=r(C)+Vr′(C)·dC/dV。'
            '整理为 dC/dV=−r(C)/[q+Vr′(C)]<0，因为 r(C)>0、q>0、V≥0、r′(C)>0。'
            '因此小幅增加体积会使出口浓度降低。依据 [R-CSTRDERIVATIVE]。')


def power_law_volume_ratio(q):
    if not ('稳态' in q and '单一' in q and '不可逆' in q
            and re.search(r'等温|恒温',q) and re.search(r'恒密度|等密度|恒体积流量',q)
            and re.search(r'全混釜|cstr',q) and re.search(r'平推|活塞流|pfr',q)
            and re.search(r'(?:同一|相同)进料',q)
            and re.search(r'v_?cstr\s*/\s*v_?pfr',q)
            and not re.search(r'非等温|非稳态|变密度|不同进料|(?<!不)可逆|串联|回流|平行|'
                              r'加料|压降|选择性|还求|另求|多组分|换热',q)):
        return None
    end=r'(?=\s*(?:[,;。；、!?]|$))'
    expression=r'\(?\s*('+NUMBER+r')(?:\s*/\s*('+NUMBER+r'))?\s*\)?'
    laws=re.findall(r'(?<![a-z0-9_])-\s*r_?a\s*=\s*k\s*[·*]?\s*c_?a\s*\^\s*'+expression+end,q)
    conversions=re.findall(r'转化率\s*(?:均|都)?\s*(?:为|=|达)?\s*(?:x(?:_?a)?\s*=\s*)?('+NUMBER+r')\s*(%?)'+end,q)
    if len(laws)!=1 or len(conversions)!=1:
        return None
    numerator,denominator=laws[0]
    figure,percent=conversions[0]
    try:
        n=number(numerator)/number(denominator or '1')
        x=number(figure)/(100 if percent else 1)
        require(0<x<1,'计算两体积之比要求 0<X<1。零转化率时两者所需体积都为零。')
        common=dict(n=str(n),x=str(x),k='1',c0='1',q='1')
        plug=homogeneous('平推流',common).values['v']
        mixed=homogeneous('全混釜',common).values['v']
        if n>0:
            relation='逆速率随转化率上升，矩形大于积分，故全混釜体积大。'
        elif n<0:
            relation='逆速率随转化率下降，矩形小于积分，故全混釜体积小。'
        else:
            relation='逆速率为常数，矩形和积分相等。'
        return Solution(dict(volume_ratio=mixed/plug),
            f'令 n={n:.9g}、目标转化率 X={x:.9g}。等温恒密度下 C_A=C_A0(1−X)。'
            '平推按沿程积分，归一化面积 ∫₀ˣ(1−z)^(−n)dz。全混按出口速率，面积 X(1−X)^(−n)。'
            f'公共因子 q/[k C_A0^(n−1)] 在比值里约去。本题全混面积 {mixed:.10g}、平推面积 {plug:.10g}。'
            +relation,'[R-RATECOMPARISON] 反应工程3.1.pdf 第 12–14、20–23 页').report()
    except (ValueError,ArithmeticError) as error:
        return '暂不能求得可靠数值。'+str(error)


def batch_variable_volume_values(q, exponential, linear):
    from 气相与复合反应 import assignment

    k = assignment(q, 'k', INVERSE_TIME_UNIT)
    t = assignment(q, 't', TIME_VALUE_UNIT)
    c0 = assignment(q, r'c_?a?_?0', r'\s*(kmol|mmol|mol)\s*/\s*(l|m\^?3)(?![a-z0-9^/])')
    ratio = assignment(q, r'v(?:\s*\(\s*t\s*\))?\s*/\s*v(?:_?0|\s*\(\s*0\s*\))')
    law = exponential or linear
    b = assignment(q, 'b', INVERSE_TIME_UNIT) if law else None
    if not (k and t and c0 and ((law and b and not ratio) or (ratio and not law))):
        return None
    try:
        minutes = number(t[1]) * (TIME_IN_SECONDS[t[2]] / 60)
        k_min = number(k[1]) * (60 / TIME_IN_SECONDS[k[2]])
        initial = number(c0[1]) * {'kmol': 1000, 'mol': 1, 'mmol': .001}[c0[2]]
        if c0[3] != 'l':
            initial /= 1000
        require(k_min > 0 and initial > 0 and minutes >= 0, '要求 k>0、C_A0>0、t≥0。')
        if law:
            b_min = number(b[1]) * (60 / TIME_IN_SECONDS[b[2]])
            signed_change = (-1 if law[1] == '-' else 1)*b_min*minutes
            if linear:
                require(signed_change > -1, '线性体积律在所给时间的体积必须为正。')
            log_volume = math.log1p(signed_change) if linear else signed_change
        else:
            require(number(ratio[1]) > 0, '该时刻的体积比必须为正。')
            log_volume = math.log(number(ratio[1]))
        log_amount = -k_min*minutes
        amount, volume = math.exp(log_amount), math.exp(log_volume)
        concentration = math.exp(log_amount-log_volume)
        require(amount > 0 and volume > 0 and concentration > 0
                and math.isclose(concentration*volume, amount, rel_tol=1e-10),
                '剩余量或体积超出稳定计算范围。')
        return Solution({'na_ratio': amount, 'x': -math.expm1(log_amount), 'volume_ratio': volume,
                         'concentration_ratio': concentration, 'ca': initial*concentration},
                        '闭式间歇，无进出料。A 的净生成速率为 −kC_A，dN_A/dt=−kN_A。'
                        '先将 k 和 t 换到同一时间单位。na_ratio=N_A/N_A0=exp(−kt)，'
                        '物质的量转化率 x=1−na_ratio。由 C_A/C_A0=(N_A/N_A0)/[V(t)/V(0)] 求浓度。'
                        '已用浓度比乘体积比回代核对剩余量比例。',
                        'A 组分的闭式间歇物料衡算').report()
    except (ValueError, ArithmeticError) as error:
        return '暂不能可靠计算。' + str(error)


def batch_variable_volume_proof(q):
    consumes_a = re.search(r'(?<![a-z])a(?![a-z])[^,。；]{0,30}(?:一阶|一级)[^,。；]{0,12}(?:消耗|分解)|'
                           r'(?:一阶|一级)[^,。；]{0,14}(?:消耗|分解)\s*a(?![a-z])', q)
    request = re.search(r'(?:求|推导|写出|给出)[^。；?]{0,80}(?:浓度|c_?a\s*\(\s*t\s*\)|剩余量|转化率)', q)
    if not ('间歇' in q and consumes_a and request
            and re.search(r'体积[^。；]{0,28}v\s*\(\s*t\s*\)|v\s*\(\s*t\s*\)\s*=', q)):
        return None
    with_flows = re.sub(r'(?:无|没有|不进行)(?:任何)?(?:进出料|进料和出料|进料及出料|进料|出料)', '', q)
    if re.search(r'半间歇|半批|半连续|非封闭|补料|进料|出料|流入|流出|通入|排出|连续反应|'
                 r'非等温|不等温|变温|温度变化|(?<![a-z])k\s*(?:\(|随|不固定)|速率常数随|'
                 r'(?<!不)可逆|非一阶|非一级|二阶|二级|连串|平行|a\s*(?:和|与|\+)\s*b|'
                 r'生成\s*a(?![a-z])|比较|半衰期', with_flows):
        return None
    if re.search(r'温度|压力|热量|速率常数|反应速率|何时|何种时间|所需时间|达到|剩余(?:多少|几)\s*(?:mol|摩尔)', q[request.start():]):
        return None
    stated_rate = re.search(r'(-\s*)?(?<![a-z])r_?a\s*=\s*([+-]?)\s*k', q)
    if stated_rate and bool(stated_rate[1]) == (stated_rate[2] == '-'):
        return None

    assignment = re.search(r'v\s*\(\s*t\s*\)\s*=\s*([^。,;!？?]+)', q)
    volume = re.sub(r'\s+', '', assignment[1]) if assignment else ''
    exponential = re.fullmatch(r'v_?0\*?(?:exp|e\^)\(([+-]?)b\*?t\)', volume)
    linear = re.fullmatch(r'v_?0\*?\(1([+-])b\*?t\)', volume)
    if re.search(r'(?<![a-z])(?:k|b|t|c_?a?_?0)\s*=\s*[+-]?(?:\d|\.\d)|在\s*t\s*=', q):
        if volume and not (exponential or linear):
            return None
        return batch_variable_volume_values(q, exponential, linear)
    if re.search(r'转化率|剩余量|再求|另求|同时求|分别求|具体数值', q):
        return None
    result = 'C_A(t)=C_A0[V(0)/V(t)]exp(−kt)。'
    if exponential:
        term = 'k−b' if exponential[1] == '-' else 'k+b'
        result = f'dC_A/dt=−({term})C_A，C_A(t)=C_A0 exp[−({term})t]。k 和 b 均为时间的倒数。'
    elif linear:
        factor = '1−bt' if linear[1] == '-' else '1+bt'
        result = f'C_A(t)=C_A0 exp(−kt)/({factor})，适用时间内要求 {factor}>0。'
    return ('闭式间歇阶段无进出料，恒定 k>0 时 A 的净生成速率为 r_A=−kC_A。'
            '设 N_A=C_A V，由物料衡算 dN_A/dt=−kN_A，N_A(t)=N_A(0)exp(−kt)。'
            '展开 d(C_A V)/dt 后得 dC_A/dt=−[k+V′(t)/V(t)]C_A，要求 V(t)>0。'
            + result + '回代时 C_A V 随反应衰减，恒容极限为 C_A=C_A0 exp(−kt)。')


def pfr_concentration_sensitivity(q):
    if not (re.search(r'平推|活塞流|(?<![a-z])pfr(?![a-z])', q)
            and re.search(r'等温|恒温', q) and re.search(r'恒密度|等密度|恒体积流量', q)
            and re.search(r'(?<!不)固定\s*(?:的|同一)?\s*(?:停留时间|空时|τ)|'
                          r'(?:停留时间|空时|τ)(?:\s*(?:和|及|与|、)\s*(?:速率常数|k))?'
                          r'\s*(?:保持)?\s*(?:固定|不变|恒定)', q)
            and (re.search(r'dc_?out\s*/\s*dc_?in', q)
                 or (re.search(r'入口浓度|进料浓度|c_?in', q) and re.search(r'出口浓度|c_?out', q)
                     and re.search(r'导数|灵敏度|敏感度', q)))):
        return None
    if re.search(r'非等温|不等温|变温|变密度|非恒密度|变体积|非稳态|压降|回流|旁路|'
                 r'(?:停留时间|空时|τ)\s*(?:随|可变|不固定)|变速率|速率常数(?:随|不固定)|'
                 r'(?<![a-z])k\s*(?:\(|随|不固定)|'
                 r'(?<!不)可逆|串联|连串|平行|多反应|c_?b\b|a\s*(?:和|与|\+)\s*b|'
                 r'分别|比较|再求|另求|同时求|还求|并求|转化率|热点温度|具体数值|'
                 r'(?<![a-z])(?:k|τ|c_?in)\s*=\s*[+-]?(?:\d|\.\d)', q):
        return None
    rates = re.findall(r'(?<![a-z])(-\s*)?r_?a\s*=\s*([^,;。!?\n]+)', q)
    orders = re.findall(r'(?<![a-z_])n\s*=\s*('+NUMBER+r')(?:\s*/\s*([0-9]+))?(?![a-z\d./])', q)
    if len(rates) > 1 or len(orders) > 1:
        return None
    try:
        declared = number(orders[0][0])/number(orders[0][1] or '1') if orders else None
        if rates:
            sign, expression = rates[0]
            expression = re.sub(r'\s*(?:反应|消耗)\s*$', '', expression.strip())
            if not sign:
                if not expression.startswith('-'):
                    return None
                expression = expression[1:].lstrip()
            law = re.fullmatch(r'k\s*[·*×]?\s*c_?a\s*(?:\^\s*(\([^()]+\)|n|'+NUMBER+r')|([23]))?',
                               expression)
            if not law:
                return None
            exponent = law[1] or law[2] or '1'
            order = declared if exponent == 'n' else float(Fraction(exponent.strip('()').replace(' ', '')))
        else:
            level = re.search(r'(?<![a-z])a(?![a-z])[^,。；]{0,20}([零一二三])[级阶][^,。；]{0,10}(?:消耗|分解)|'
                              r'([零一二三])[级阶][^,。；]{0,10}(?:消耗|分解)\s*a(?![a-z])', q)
            if not level:
                return None
            order = float('零一二三'.index(level[1] or level[2]))
        if declared is not None and order != declared:
            return None
    except (ValueError, ArithmeticError):
        return None
    relation = '对 n≠1，C_out^(1−n)=C_in^(1−n)+(n−1)kτ。对 n=1，C_out=C_in exp(−kτ)。'
    if order == 2:
        relation = ('积分得 1/C_out−1/C_in=kτ。因此 C_out=C_in/(1+kτC_in)，'
                    'dC_out/dC_in=1/(1+kτC_in)²>0，kτC_in 无量纲。')
    label = f'n={order:g}。' if order is not None else ''
    return ('取 k>0、C_in>0、τ≥0。等温、恒体积流量的稳态平推流按 −r_A=k C_A^n 消耗。'
            + label + '在 C_out>0 的区间，τ=∫_{C_out}^{C_in} dC_A/(kC_A^n)。'
            '保持 τ、k 固定，对积分上下限求导，'
            '0=1/(k C_in^n)−[1/(k C_out^n)]·dC_out/dC_in，'
            '因此 dC_out/dC_in=(C_out/C_in)^n>0。'
            + relation + 'τ=0 时导数为 1。n<1 若已经耗尽，正浓度段的导数式止于耗尽边界。'
            '依据 [R-FLOW] 反应工程3.1.pdf 第 12–14 页。')


def mixed_first_order_series(q):
    if not (all(word in q for word in ('单一', '不可逆', '稳态', '转化率'))
            and re.search(r'串联|串接', q) and re.search(r'等温|恒温', q)
            and re.search(r'恒密度|等密度|恒体积流量', q) and re.search(r'一级|一阶', q)
            and re.search(r'(?:一台|一个|单台)\s*(?:全混釜|cstr)', q)
            and re.search(r'(?:一段|一台|一个|单段)\s*(?:平推|活塞流|pfr)', q)
            and re.search(r'顺序|次序|互换|先后', q)):
        return None
    conditions = re.sub(r'(?:无|不加|没有)(?:任何)?(?:新增进料|补料|级间进料|回流|旁路)', '', q)
    if re.search(r'非等温|不等温|非稳态|非恒密度|变密度|二级|二阶|零级|非一级|非一阶|'
                 r'回流|旁路|补料|新增进料|级间进料|不同温度|不同速率常数|各级速率常数不同|'
                 r'再求|另求|分别求.{0,12}(?:级|级间|中间)|热量|压降', conditions):
        return None

    from 气相与复合反应 import assignment

    rate = assignment(q, 'k', INVERSE_TIME_UNIT)
    pfr = assignment(q, r'(?:τ|tau)_?p(?:fr)?|平推(?:流|管|段)?(?:的)?空时', TIME_VALUE_UNIT)
    cstr = assignment(q, r'(?:τ|tau)_?c(?:str)?|全混釜(?:的)?空时', TIME_VALUE_UNIT)
    if not (rate and pfr and cstr):
        return None
    try:
        k = number(rate[1])*(60/TIME_IN_SECONDS[rate[2]])
        tau_p = number(pfr[1])*(TIME_IN_SECONDS[pfr[2]]/60)
        tau_c = number(cstr[1])*(TIME_IN_SECONDS[cstr[2]]/60)
        require(k > 0 and min(tau_p,tau_c) >= 0, 'k 必须为正，两级空时须非负。')
        remaining_log = -k*tau_p-math.log1p(k*tau_c)
        return Solution({'x': -math.expm1(remaining_log), 'fa_ratio': math.exp(remaining_log)},
                        '等温恒体积流量、单一不可逆一级、级间无加料或回流。'
                        '平推流积分给 C_P,out/C_P,in=exp(−kτ_P)。'
                        '全混釜的稳态物料衡算给 C_C,out/C_C,in=1/(1+kτ_C)。'
                        '两级剩余分率相乘，因此 X=1−exp(−kτ_P)/(1+kτ_C)。'
                        '换算到同一时间单位后，两种串联顺序的总转化率相同，中间状态可不同。',
                        '[R-FLOW] 反应工程3.1.pdf PDF 第 12–14、20–23 页').report()
    except (ValueError, ArithmeticError) as error:
        return '暂不能可靠计算。' + str(error)


def natural_solution(question):
    """Use a direct balance only when the question establishes its conditions."""
    gas_answer = multicomponent_question(question) or gas_question(question)
    if gas_answer:
        return gas_answer
    q = unicodedata.normalize('NFKC', question).lower().replace('−','-')
    comparison = (compare_equal_tanks(q) or compare_first_order_reactors(q) or power_law_volume_ratio(q)
                  or volume_trend_proof(q) or cstr_volume_derivative(q))
    if comparison:
        return comparison
    proof = batch_variable_volume_proof(q) or pfr_concentration_sensitivity(q) or mixed_first_order_series(q)
    if proof:
        return proof
    if re.search(r'非等温|变密度|非一级|非一阶|二级|零级|(?<!不)可逆|比较|改为|变成|假定错误|还求|同时求|分别求',q):
        return None
    if not ('等温' in q and re.search(r'一级|一阶',q)):
        return None
    if ('球形' in q and '半径' in q and re.search(r'求[^。]*(?:有效因子|有效系数|η)',q)
            and not re.search(r'外膜|圆柱|直径为|用直径|以直径',q)):
        route = '球形'
        patterns = {'phi': r'(?:\bphi|φ|ϕ)\s*='}
    elif re.search(r'等密度|恒密度|流量恒定|恒定流量|恒体积流量',q) and '求转化率' in q:
        if re.search(r'轴向扩散|轴向弥散|一维扩散',q) and ('开式' in q) != ('闭式' in q):
            route = '开式' if '开式' in q else '闭式'
            patterns = {'pe': r'\bpe\s*=', 'da':r'(?:\bda|k\s*τ)\s*='}
        elif all(term in q for term in ('等容','全混','串联')):
            route = '多釜'
            patterns = {'n': r'\bn\s*=', 'da':r'(?:\bda|k\s*τ)\s*='}
        else:
            return None
    else:
        return None
    params = {}
    spans = []
    for key, pattern in patterns.items():
        matches = list(re.finditer(pattern+r'\s*('+NUMBER+r')(?![a-z0-9.])',q))
        if len(matches) != 1:
            return None
        match = matches[0]
        params[key] = match[1]
        spans.append(match.span())
    rest = q
    for start,end in sorted(spans,reverse=True):
        rest = rest[:start]+rest[end:]
    if re.search(NUMBER,rest):
        return None
    try:
        model = sphere(params) if route == '球形' else flow_model(route,params)
        return model.report()
    except (ValueError,ArithmeticError):
        return None
