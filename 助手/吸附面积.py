"""BET regression for explicitly paired nitrogen adsorption measurements."""

import math
import re

from 数值工具 import NUMBER, line_fit


PRESSURE = {'mmhg':101325/760,'torr':101325/760,'pa':1.,'kpa':1000.,'mpa':1e6,'atm':101325.}
PRESSURE_UNIT = r'(mmhg|torr|kpa|mpa|atm|pa)(?![a-z])'
SATURATION = re.compile(r'(?:饱和蒸[气汽]压|蒸[气汽]压|(?<![a-z\d_])p_?0(?![a-z\d_]))'
                        r'\s*(?:为|是|取|=|:)?\s*('+NUMBER+r')\s*'+PRESSURE_UNIT)
P_HEADER = re.compile(r'(?:压力\s*(?:p\s*)?|(?<![a-z\d_])p\s*)[/(:]\s*'+PRESSURE_UNIT)
V_HEADER = re.compile(r'(?:吸附量\s*(?:v\s*)?|(?<![a-z\d_])v\s*)[/(:]\s*'
                      r'(?:cm\^?3|ml)(?![a-z\d])(?:\s*\(\s*(?:标准状态|stp)\s*\))?'
                      r'\s*(/\s*g\b|[·*]\s*g\s*\^?\s*-1\b)?')
ROW = re.compile(r'\s*[|]?\s*'+NUMBER+r'(?:[\s|,、]+(?:'+NUMBER+r')){1,3}\s*[|]?\s*')
MASS = re.compile(r'(?:(?:催化剂|样品)\s*质量|样品称取)\s*(?:m\s*)?(?:为|=|:)?\s*'
                  r'('+NUMBER+r')\s*(mg|kg|g)(?![a-z])')
N2_AREA = 0.162e-18
AVOGADRO = 6.02214076e23
STP_MOLAR_VOLUME = 22414.0


def paired_data(q):
    rows = [re.findall(NUMBER, line) for line in q.splitlines() if ROW.fullmatch(line)]
    if not rows or len({len(row) for row in rows})!=1 or len(rows[0]) not in (2,4):
        return None
    values = sorted((float(row[index]),float(row[index+1]))
                    for row in rows for index in range(0,len(row),2))
    points = [(p,v) for p,v in values if (p,v)!=(0.,0.)]
    if len(points)<2 or len({p for p,_ in points})!=len(points):
        return None
    return points


def fitted_region(points,p0):
    x = [p/p0 for p,_ in points]
    v = [volume for _,volume in points]
    signal = [amount*(1-ratio) for amount,ratio in zip(v,x)]
    y = [a/b for a,b in zip(x,signal)]
    fits = []
    for start in range(len(x)-1):
        for stop in range(start+2,len(x)+1):
            if signal[stop-1]<=signal[stop-2]:
                break
            slope,intercept,r2 = line_fit(x[start:stop],y[start:stop])
            if intercept<=0 or slope+intercept<=0 or r2 is None:
                continue
            vm = 1/(slope+intercept)
            c = (slope+intercept)/intercept
            layer_x = 1/(1+math.sqrt(c))
            if x[start]<=layer_x<=x[stop-1] and min(v[start:stop])<=vm<=max(v[start:stop]):
                fits.append((stop-start,r2,start,slope,intercept,vm,c,layer_x))
    return max(fits,key=lambda fit:(fit[0],fit[1])) if fits else None


def bet_surface_answer(q):
    if not (re.search(r'氮气|(?<![a-z0-9])n\s*_?\s*2(?![a-z0-9])',q)
            and re.search(r'bet|吸附法|测得.{0,18}吸附量|等温线',q)
            and re.search(r'比表面积|求.{0,14}表面积|单层饱和量',q)
            and re.search(r'标准状态|\bstp\b',q)):
        return None
    if re.search(r'langmuir|朗缪尔|脱附支线|另一组|另一种催化剂|体积基准不同|全部数据|过原点'
                 r'|指明.{0,8}范围|(?:指定|限定|采用|选用).{0,24}(?:区间|范围)|\b1\s*bar\b',q):
        return None
    p_units = set(P_HEADER.findall(q))
    bases = {bool(unit) for unit in V_HEADER.findall(q)}
    saturation = set(SATURATION.findall(q))
    masses = set(MASS.findall(q))
    points = paired_data(q)
    if len(p_units)!=1 or len(bases)!=1 or len(saturation)!=1 or len(masses)>1 or not points:
        return None
    p_unit, = p_units
    per_gram, = bases
    (raw,unit), = saturation
    p0 = float(raw)*PRESSURE[unit]/PRESSURE[p_unit]
    if not math.isfinite(p0) or not all(0<p<p0 and 0<v<math.inf for p,v in points):
        return ('题给压力应统一单位后满足 0<p<p₀，吸附体积须为正。'
                '请核对样品数据和饱和蒸气压。依据 [R-ALBUM-BET]。')
    mass = None
    if masses:
        (raw,unit), = masses
        mass = float(raw)*{'mg':1e-3,'g':1.,'kg':1000.}[unit]
        if not 0<mass<math.inf:
            return '样品质量须为正值。依据 [R-ALBUM-BET]。'
    fit = fitted_region(points,p0)
    if fit is None:
        return ('表内暂未找到同时满足正截距、v(1−x) 递增及单层点落在选区内的连续配对数据。'
                '请核对原表压力与吸附量，或补充低压区测点。依据 [R-ALBUM-BET]。')

    count,r2,start,slope,intercept,vm,c,layer_x = fit
    area = vm*AVOGADRO*N2_AREA/STP_MOLAR_VOLUME
    unit = 'mmHg' if p_unit=='mmhg' else 'kPa' if p_unit=='kpa' else 'MPa' if p_unit=='mpa' else 'Pa' if p_unit=='pa' else p_unit
    picked = '、'.join(f'{p:.8g}' for p,_ in points[start:start+count])
    x_low = points[start][0]/p0
    x_high = points[start+count-1][0]/p0
    if per_gram:
        result = f'已知吸附量按每克计，BET 比表面积约 {area:.6g} m²/g。'
    elif mass:
        result = f'样品总表面积约 {area:.6g} m²，按样品质量 {mass:.6g} g 换算，比表面积约 {area/mass:.6g} m²/g。'
    else:
        result = (f'若表值为整份样品吸附量，样品总表面积约 {area:.6g} m²。'
                  f'比表面积为 {area:.6g}/m_s m²/g，其中 m_s 用 g，题面需要给出样品质量或确认单位。'
                  f'若表值已按每克计，BET 比表面积约 {area:.6g} m²/g。')
    volume_unit = 'cm³(STP)/g' if per_gram else 'cm³(STP)'
    fit_quality = f'R²={r2:.7g}。' if count>2 else '两点可作线性估算，无法检验拟合残差。'
    return (
        f'结论\n{result}\n'
        f'推导\n先统一压力单位，p₀={p0:.8g} {unit}。所有 {len(points)} 个 (p,v) 按压力排序成同一等温线。'
        f'取 p={picked} {unit}，相对压力区间 {x_low:.7g}–{x_high:.7g}。'
        '以 x=p/p₀ 为横轴、y=p/[v(p₀−p)] 为纵轴，使用 Excel 带截距的一元线性趋势线。\n'
        f'y={slope:.9g}x+{intercept:.9g}，v_m=1/(m+b)={vm:.8g} {volume_unit}，C=1+m/b={c:.8g}。'
        f'标准态摩尔体积用 22414 cm³/mol，N₂ 分子截面积 0.162 nm²。'
        f'表面积换算系数 N_Aσ/22414={AVOGADRO*N2_AREA/STP_MOLAR_VOLUME:.7g} m²/cm³。\n'
        f'复核\n选取满足 v(1−x) 递增、C>0 和单层相对压力 {layer_x:.7g} 落在区间内的连续数据。'
        f'{fit_quality}依据 [V6.1-09]、[R-ALBUM-BET]。'
    )
