"""Independent unit conversion and force or diffusion balances for a single sphere."""
import math
import re
from 数值工具 import NUMBER, TIME, TIME_IN_SECONDS, normalize_numeric_text
from 确定性求解 import ergun_coefficients, number, sphere
from 草稿校核 import normalized_units, quantity_product, unit_basis
from 进阶校核 import GAS_CONSTANT


LENGTH = r'(?:μm|um|mm|cm|m)'
METERS = {'μm':1e-6, 'um':1e-6, 'mm':1e-3, 'cm':1e-2, 'm':1}


def finite_cylinder_evidence(question):
    """Apply the stated second-order equivalent-slab efficiency with the entire cylinder surface."""
    q = normalized_units(question).replace('_cat','')
    if not (all(word in q for word in ('有限圆柱','本征','表观密度','等效平板','理想'))
            and re.search(r'等温|恒温',q) and re.search(r'二级|二阶',q)
            and re.search(r'(?:整个|全部)外表面(?:均|都)?可传质|端面和侧面均传质',q)
            and re.search(r'tanh\s*[φΦ]|tanh\s*\(\s*[φΦ]',q,re.I)):
        return None
    if re.search(r'非等温|非恒温|不等温|端面无通量|端面不传质|单端|空心|封堵|副反应|外膜不可忽略|表面压力未知',q):
        return None
    value = r'('+NUMBER+r')\s*'
    assign = r'\s*(?:均|分别)?\s*(?:为|=|是|:)?\s*'
    equal = re.findall(r'(直径|半径)\s*(?:和|与)\s*高度均'+assign+value+'('+LENGTH+r')\b',q)
    if len(equal)==1:
        label, size, unit = equal[0]
        axial = [(size,unit)]
    elif not equal:
        diameters = re.findall(r'(直径|半径)'+assign+value+'('+LENGTH+r')\b',q)
        axial = re.findall(r'高度'+assign+value+'('+LENGTH+r')\b',q)
        if len(diameters)!=1:
            return None
        label,size,unit = diameters[0]
    else:
        return None
    factor = re.findall(value+r'q_?v\s*\(\s*c_?s\s*\)',q,re.I)
    pressures = re.findall(r'\bp_?a_?s'+assign+value+r'(MPa|kPa|Pa)\b',q,re.I)
    basis = re.findall(r'\bp_?a\s*用\s*(MPa|kPa|Pa)\b',q,re.I)
    coefficients = re.findall(r'\bq_?m'+assign+value+r'\s*p_?a\s*\^?2\s*((?:kmol|mmol|mol)\s*/\s*\((?:kg|g)\s*[·⋅*]\s*(?:s|min|h)\))',q,re.I)
    density = re.findall(r'表观密度'+assign+value+r'((?:kg|g)\s*/\s*(?:m|cm)\^?3)',q)
    diffusivity = re.findall(r'有效扩散系数'+assign+value+r'((?:m|mm|cm)\^?2\s*/\s*(?:s|min|h))',q)
    temperature = re.findall(r'温度'+assign+value+r'(K|°C)(?![a-zA-Z])',q)
    if any(len(parts)!=1 for parts in (axial,factor,pressures,basis,coefficients,density,diffusivity,temperature)):
        return None
    try:
        radius = number(size)*METERS[unit]/(2 if label=='直径' else 1)
        height = number(axial[0][0])*METERS[axial[0][1]]
        ratio = number(factor[0])
        pressure_units = {'pa':1,'kpa':1000,'mpa':1e6}
        surface = number(pressures[0][0])*pressure_units[pressures[0][1].lower()]
        coef,power_units = coefficients[0]
        k_mass = number(coef)*unit_basis(power_units)[1]/pressure_units[basis[0].lower()]**2
        rho = number(density[0][0])*unit_basis(density[0][1])[1]
        de = number(diffusivity[0][0])*unit_basis(diffusivity[0][1])[1]
        temp = number(temperature[0][0])+(273.15 if temperature[0][1]=='°C' else 0)
        if min(radius,height,ratio,surface,k_mass,rho,de,temp)<=0:
            return None
        surface_c = surface/(GAS_CONSTANT*temp)
        k_v = (rho*k_mass)*(GAS_CONSTANT*temp)**2
        volumetric = k_v*surface_c**2
        length = radius*height/(2*(radius+height))
        phi = length*math.sqrt(ratio*k_v*surface_c/de)
        eta = math.tanh(phi)/phi
        if not all(map(math.isfinite,(k_v,volumetric,length,phi))) or not 0<eta<=1:
            return None
    except (ValueError,ArithmeticError):
        return None
    return (f'统一换成 mol、m、kg、Pa 和 K。用 p=RTC 得表面 C_s={surface_c:.10g} mol/m³。'
            f'本征率从压力换到浓度并乘颗粒表观密度，得到 q_v=k_v C_A²，k_v={k_v:.10g} m³/(mol·s)，'
            f'表面 q_vs={volumetric:.10g} mol/(m³·s)。'
            '圆柱体积为 πr²h，外面积包括侧面 2πrh 和两个端面 2πr²。'
            f'特征长度 L=V_p/A_p={length*1000:.10g} mm。'
            f'按题给公式 Φ=L√({ratio:.10g} q_vs/(D_e C_s))={phi:.10g}，η≈tanh(Φ)/Φ={eta:.10g}。'
            '此为规定的等温、固定表面浓度和内扩散条件下的等效平板估计。'
            '严格有限圆柱模型包含径向和轴向二级扩散反应。')


def spherical_size_film_evidence(question):
    """Scale the internal effectiveness and the external transfer area separately."""
    q = normalize_numeric_text(question)
    if not (all(term in q for term in ('气固','球形','多孔','本征质量基准','体相浓度','有效扩散系数','外膜系数','单位颗粒质量'))
            and re.search(r'等温|恒温',q) and re.search(r'一级|一阶',q)
            and re.search(r'外膜系数[^。;]{0,20}相同',q)
            and re.search(r'g\s*=\s*k_?g\s*a_?m\b',q)
            and re.search(r'h\s*=\s*η\s*k_?m\b',q)
            and re.search(r'coth\s*[φΦ]',q,re.I)):
        return None
    if re.search(r'非等温|非一级|密度不同|外膜系数改变|非球形|温升|外膜忽略|内扩散忽略|形状改变',q):
        return None
    moduli = re.findall(r'[φΦ]_?1\s*=\s*('+NUMBER+r')',q,re.I)
    ratio = re.findall(r'\bg_?1\s*/\s*h_?1\s*=\s*('+NUMBER+r')',q)
    scales = re.findall(r'(?:半径|直径)(?:变为|缩为|增为)(?:原来的?)?\s*('+NUMBER+r')\s*倍',q)
    if re.search(r'(?:半径|直径)减半',q):
        scales.append('.5')
    if any(len(items)!=1 for items in (moduli,ratio,scales)):
        return None
    try:
        phi1,x,scale = [number(items[0]) for items in (moduli,ratio,scales)]
        if min(phi1,x,scale)<=0:
            return None
        phi2 = phi1*scale
        eta1,eta2 = [sphere({'phi':str(phi)}).values['eta'] for phi in (phi1,phi2)]
        chi = eta2/eta1
        gain = chi*(x+1)/(x+scale*chi)
        if not math.isfinite(gain) or gain<=0:
            return None
    except (ValueError,ArithmeticError):
        return None
    return (f'令 s=R₂/R₁={scale:.10g}，同种球形颗粒的 φ 随半径成比例，所以 φ₂=sφ₁={phi2:.10g}。'
            f'用题给球形关系得 η₁={eta1:.10g}、η₂={eta2:.10g}。'
            '球的外表面积/质量等于 3/(ρ_pR)，因此 G₂/G₁=1/s；'
            f'H₂/H₁=η₂/η₁=χ={chi:.10g}，H=η k_m。'
            '以颗粒质量列准稳态衡算 G(C_b−C_s)=HC_s，同一宏观正耗率 r_m=HC_s=C_bGH/(G+H)。'
            f'记 x=G₁/H₁={x:.10g}，体相浓度相同时耗率倍数 r_m,2/r_m,1=χ(x+1)/(x+sχ)={gain:.10g}。')


def particle_sizes(q):
    sized=r'('+NUMBER+r')\s*('+LENGTH+r')?'
    geometry=re.search(r'(直径|半径)\s*(?:分别)?\s*(?:为|是|=|:)?\s*('+
                       sized+r'(?:\s*[、,和及与或]\s*'+sized+r')*)',q)
    if not geometry:
        return None
    parts=re.findall(sized,geometry[2])
    units={unit for _,unit in parts if unit}
    if not units or (len(units)!=1 and any(not unit for _,unit in parts)):
        return None
    shared=next(iter(units))
    return geometry[1],[number(value)*METERS[unit or shared] for value,unit in parts]


def spherical_diffusion_evidence(question):
    q=normalize_numeric_text(question)
    if not ('球形' in q and re.search(r'等温|恒温',q) and '一级' in q
            and re.search(r'内扩散|有效因子|效率因子',q)
            and re.search(r'外(?:膜|扩散)(?:阻力|影响)?(?:可|可以)?忽略|忽略外(?:膜|扩散)|无外(?:膜|扩散)',q)):
        return None
    if re.search(r'非等温|非一级|(?:不|不可|不能)忽略外|外膜(?:阻力)?不可忽略|圆柱|平板|非球形|非恒定|不恒定',q):
        return None
    kinetics=re.findall(r'(?<![a-z\d_])k(?:_?v)?\s*(?:=|为|:)\s*('+NUMBER+r')\s*'+TIME+r'\s*\^?-1(?!\d)',q)
    diffusivity=re.findall(r'(?<![a-z\d_])d_?e\s*(?:=|为|:)\s*('+NUMBER+r')\s*('+LENGTH+
                           r')\s*\^?2\s*/\s*'+TIME+r'(?![a-z])',q)
    if len(kinetics)!=1 or len(diffusivity)!=1:
        return None
    try:
        sizes=particle_sizes(q)
        if not sizes or min(sizes[1])<=0:
            return None
        measure,lengths=sizes
        k=number(kinetics[0][0])/TIME_IN_SECONDS[kinetics[0][1]]
        value,unit,time=diffusivity[0]
        de=number(value)*METERS[unit]**2/TIME_IN_SECONDS[time]
        if k<0 or de<=0:
            return None
        scale=math.sqrt(k/de)
        verified=[]
        for length in lengths:
            radius=length/2 if measure=='直径' else length
            phi=radius*scale
            eta=sphere({'phi':format(phi,'.17g')}).values['eta']
            verified.append(f'{measure}={1000*length:.8g} mm，R={radius:.9g} m，φ_R={phi:.10g}，η={eta:.10g}')
    except (ValueError,ArithmeticError):
        return None
    return (f'把 k 和 D_e 换到秒及米，k={k:.10g} s⁻¹，D_e={de:.10g} m²/s，'
            f'k/D_e={scale*scale:.10g} m⁻²。球形等温一级且外膜可忽略时，用半径 R，'
            'φ_R=R√(k/D_e)，η=3(φ_R cothφ_R−1)/φ_R²，φ_R=0 时取极限 1。'
            + '；'.join(verified)+'。')


def knudsen_sphere_evidence(question):
    """Convert a mass-basis rate and a stated Knudsen law to a sphere balance."""
    q = normalize_numeric_text(question)
    if not ('球形' in q and '一级' in q and '有效因子' in q
            and re.search(r'等温|恒温',q) and re.search(r'忽略外膜|外膜(?:阻力|影响)?可忽略',q)
            and re.search(r'(?:仅考虑|只考虑|(?:由|以)).{0,8}(?:knudsen|克努森)\s*扩散',q)
            and re.search(r'd_?0\s*用\s*cm',q) and re.search(r't\s*用\s*k',q)
            and re.search(r'm\s*用\s*(?:kg\s*/\s*kmol|g\s*/\s*mol)',q)
            and re.search(r'd_?k\s*(?:为|得|用)\s*cm\^?2\s*/\s*s',q)):
        return None
    if re.search(r'非一级|非等温|非球形|不可忽略|分子扩散也|并考虑分子扩散|曲折因子的平方|'
                 r'孔隙率随|孔径分布|表面扩散',q):
        return None
    value = r'\s*(?:为|是|=|:)?\s*('+NUMBER+r')\s*'
    latter = r'(?=\s*(?:[,;。！？!?、]|$))'
    data = [re.findall(label+value+ending+latter,q) for label,ending in (
        (r'(?:颗粒|球体)(?:的)?直径',r'('+LENGTH+r')'),
        (r'(?:平均)?孔径',r'('+LENGTH+r')'),
        (r'(?:单位质量)?孔容',r'('+LENGTH+r')\^?3\s*/\s*(kg|g)'),
        (r'(?:颗粒)?孔隙率',r'(%?)'),
        (r'曲折因子',r''),
        (r'(?:反应)?温度',r'(°\s*c|k)'),
        (r'(?:反应物)?摩尔质量',r'(?:kg\s*/\s*kmol|g\s*/\s*mol)'),
        (r'(?<![a-z0-9_])k_?m',r'('+LENGTH+r')\^?3\s*/\s*\((kg|g)\s*[·*]\s*'+TIME+r'\)'),
    )]
    prefactors = re.findall(r'(?<![a-z0-9_])d_?k\s*=\s*('+NUMBER+r')\s*\*?\s*d_?0\s*\*?\s*'
                            r'(?:√|sqrt)\s*\(\s*t\s*/\s*m\s*\)',q)
    if len(prefactors)!=1 or any(len(column)!=1 for column in data):
        return None
    diameter,pore,pore_volume,void,tort,temperature,mass,rate = (column[0] for column in data)
    mass_g = {'g':1,'kg':1000}
    try:
        radius_cm = 50*number(diameter[0])*METERS[diameter[1]]
        d_cm = 100*number(pore[0])*METERS[pore[1]]
        v_cm = number(pore_volume[0])*(100*METERS[pore_volume[1]])**3/mass_g[pore_volume[2]]
        epsilon = number(void[0])/(100 if void[1] else 1)
        absolute = number(temperature[0])+(273.15 if '°' in temperature[1] else 0)
        k_mass = number(rate[0])*(100*METERS[rate[1]])**3/(mass_g[rate[2]]*TIME_IN_SECONDS[rate[3]])
        tortuosity,molar_mass,coefficient = map(number,(tort,mass,prefactors[0]))
        if not (min(radius_cm,d_cm,v_cm,absolute,molar_mass,k_mass,coefficient)>0
                and d_cm<2*radius_cm and 0<epsilon<1 and tortuosity>=1):
            return None
        density = epsilon/v_cm
        k_volume = k_mass*density
        d_k = coefficient*d_cm*math.sqrt(absolute/molar_mass)
        d_effective = epsilon*d_k/tortuosity
        phi = radius_cm*math.sqrt(k_volume/d_effective)
        factor = sphere({'phi':str(phi)}).values['eta']
        if not all(map(math.isfinite,(density,k_volume,d_k,d_effective))):
            return None
    except (ArithmeticError,ValueError):
        return None
    return (f'以一克催化剂为基准，颗粒外形体积为孔容/孔隙率，故颗粒表观密度 ρ_p=ε/V_pore={density:.10g} g/cm³。'
            f'k_v=k_mρ_p={k_volume:.10g} s⁻¹。平均孔径换算为 {d_cm:.10g} cm，'
            f'温度 {absolute:.10g} K，题给关联式得 D_K={d_k:.10g} cm²/s。'
            f'按课程的曲折因子定义，D_e=εD_K/τ={d_effective:.10g} cm²/s。'
            f'用球形颗粒半径 R={radius_cm:.10g} cm，有 φ_R=R√(k_v/D_e)={phi:.10g}，'
            f'η=3(φ_R cothφ_R−1)/φ_R²={factor:.10g}。φ_R 与 η 均无量纲。')


def molecular_pore_diffusion_evidence(question):
    """Combine separately specified molecular and Knudsen pore resistances."""
    q = normalized_units(question)
    if not (all(word in q for word in ('分子扩散','有效扩散系数','比表面积'))
            and re.search(r'圆柱(?:形)?孔',q)
            and re.search(r'Knudsen|克努森',q,re.I)
            and re.search(r'd_?0\s*用\s*cm',q,re.I) and re.search(r't\s*用\s*k',q,re.I)
            and re.search(r'm\s*用\s*(?:kg\s*/\s*kmol|g\s*/\s*mol)',q,re.I)
            and re.search(r'd_?k\s*(?:为|得|用)\s*cm\^?2\s*/\s*s',q,re.I)):
        return None
    if re.search(r'非圆柱|不是圆柱|分子扩散(?:可)?忽略|忽略分子扩散|只考虑孔扩散|颗粒变形|液相|'
                 r'表面扩散|孔径分布|曲折因子(?:的)?平方|修正乘数',q):
        return None

    number_pattern = r'('+NUMBER+r')'
    equal = r'\s*(?:=|为|是|:)?\s*'
    end = r'(?=\s*[,;。！？!?、]|$)'
    physical = (
        (r'(?:颗粒)?表观密度|ρ_?p','kg/m^3'),
        (r'比表面积|s_?g','m^2/kg'),
        (r'分子扩散系数(?:\s*d_?ab)?|d_?ab','m^2/s'),
    )
    values = []
    for label,basis in physical:
        fields = re.findall(r'(?<![A-Za-z0-9_])(?:'+label+')'+equal+r'('+NUMBER+r'[^,;。！？!?、\n]*)',q,re.I)
        if len(fields)!=1:
            return None
        parsed = quantity_product(fields[0])
        if parsed is None or parsed[0]!=unit_basis(basis)[0] or parsed[1]<=0:
            return None
        values.append(parsed[1])

    porosity = re.findall(r'(?:孔|空)隙率'+equal+number_pattern+r'\s*(%?)'+end,q)
    tortuosity = re.findall(r'曲折因子'+equal+number_pattern+end,q)
    temperature = re.findall(r'(?<![a-z\d.])'+number_pattern+r'\s*(°\s*c|k)(?![a-z])',q,re.I)
    mass = re.findall(r'(?:摩尔质量|(?<![a-z\d_])m)'+equal+number_pattern+r'\s*(?:kg\s*/\s*kmol|g\s*/\s*mol)'+end,q,re.I)
    correlation = re.findall(r'(?<![a-z\d_])d_?k\s*=\s*'+number_pattern+r'\s*[·*]?\s*d_?0\s*[·*]?\s*'
                             r'(?:√|sqrt)\s*\(\s*t\s*/\s*m\s*\)',q,re.I)
    if any(len(cells)!=1 for cells in (porosity,tortuosity,temperature,mass,correlation)):
        return None

    try:
        rho,area,gas_diffusion_si = values
        eps = number(porosity[0][0])/(100 if porosity[0][1] else 1)
        tort,molar_mass,prefactor = map(number,(tortuosity[0],mass[0],correlation[0]))
        absolute = number(temperature[0][0])+(273.15 if '°' in temperature[0][1] else 0)
        if not (0<eps<1 and tort>=1 and min(absolute,molar_mass,prefactor)>0):
            return None
        pore_m = 4*eps/(rho*area)
        molecular = gas_diffusion_si*1e4
        knudsen = prefactor*(100*pore_m)*math.sqrt(absolute/molar_mass)
        smaller,larger = sorted((molecular,knudsen))
        combined = smaller/(1+smaller/larger)
        effective = eps*combined/tort
        if not (all(map(math.isfinite,(pore_m,molecular,knudsen,combined,effective))) and effective>0):
            return None
    except (ValueError,ArithmeticError):
        return None

    return (f'圆柱形孔的孔容与孔表面积之比为 d₀/4。每单位颗粒体积孔容为 ε，'
            f'孔表面积为 ρ_pS_g，故 d₀=4ε/(ρ_pS_g)={pore_m:.10g} m={pore_m*100:.10g} cm。'
            f'按经验式的 cm、K、kg/kmol 基准，D_K={knudsen:.10g} cm²/s。'
            f'D_AB={molecular:.10g} cm²/s。两种孔内扩散阻力相加，'
            f'1/D=1/D_K+1/D_AB，所以 D={combined:.10g} cm²/s。'
            f'再换到整个颗粒的几何基准，D_e=εD/τ={effective:.10g} cm²/s。'
            '孔隙率只计可传质截面比例，曲折因子按题设除法。')


def coupled_pellet_evidence(question):
    """Bound Arrhenius variation in a sphere with constant conductivity and diffusivity."""
    q = normalized_units(question)
    if not (all(term in q for term in ('球形','一级','有效因子','上界','表面','本征'))
            and re.search(r'颗粒体积|体积基准',q)
            and re.search(r'物性[^。;]{0,15}(?:取|为)常数|恒定[^。;]{0,6}(?:物性|导热系数)',q)
            and re.search(r'(?:只|仅)考虑\s*(?:Knudsen|克努森)\s*扩散',q,re.I)
            and re.search(r'(?:等效|理想)圆柱(?:形)?孔',q)
            and re.search(r'd_?0\s*用\s*cm',q,re.I) and re.search(r'T\s*用\s*K',q)
            and re.search(r'D_?K\s*(?:为|用)\s*cm\^?2\s*/\s*s',q,re.I)):
        return None
    if re.search(r'非球形|非一级|(?<!不)可逆|非稳态|瞬态|热物性随|扩散系数随|导热系数随|副反应|内部额外热源|'
                 r'忽略内扩散|曲折因子(?:的)?平方|曲折因子未知|分子扩散也|并考虑分子扩散|表面扩散',q):
        return None

    value = r'('+NUMBER+r')'
    delim = r'(?=\s*[,;。！？!?、]|$)'
    separator = r'\s*(?:为|=|:)?\s*'
    inputs = (
        (r'(?:颗粒)?表观密度|ρ_?p','kg/m^3'),
        (r'比表面积|S_?g','m^2/kg'),
        (r'表面反应物浓度(?:\s*C_?s)?|C_?s','mol/m^3'),
        (r'有效导热系数(?:\s*λ_?e)?|λ_?e','W/(m·K)'),
        (r'ΔH','J/mol'),
        (r'活化能(?:\s*E_?a)?|E_?a','J/mol'),
        (r'k_?v','s^-1'),
    )
    values = []
    for label,units in inputs:
        # Limit the unit scan to one stated quantity, even when the sentence continues.
        expression = r'(?<![a-z\d_])(?:'+label+')'+separator+value+r'\s*([a-z^\d⁻²³·*/()\-]+)'
        matches = re.findall(expression,q,re.I)
        if len(matches)!=1:
            return None
        numeric,actual_units = matches[0]
        parsed = quantity_product(numeric+' '+actual_units)
        if parsed is None or parsed[0]!=unit_basis(units)[0]:
            return None
        values.append(parsed[1])

    temperature = re.findall(r'(?:表面温度(?:\s*T_?s)?|T_?s)'+separator+value+r'\s*(°\s*C|K)'+delim,q)
    porosity = re.findall(r'孔隙率'+separator+value+r'\s*(%?)'+delim,q)
    tortuosity = re.findall(r'曲折因子'+separator+value+delim,q)
    mass = re.findall(r'(?:摩尔质量|(?<![a-z\d_])M)'+separator+value+r'\s*(?:kg\s*/\s*kmol|g\s*/\s*mol)'+delim,q)
    correlation = re.findall(r'\bD_?K\s*=\s*'+value+r'\s*[·*]?\s*d_?0\s*[·*]?\s*'
                             r'(?:√|sqrt)\s*\(\s*T\s*/\s*M\s*\)',q)
    tolerance = re.findall(r'(?:k\s*变化|速率常数变化)[^，,。;]{0,12}?(不超过|小于|不大于)\s*'+value+r'\s*%',q)
    if any(len(matches)!=1 for matches in (temperature,porosity,tortuosity,mass,correlation,tolerance)):
        return None

    try:
        sizes = particle_sizes(q.lower())
        if not sizes or len(sizes[1])!=1:
            return None
        measure,lengths = sizes
        radius = lengths[0]/2 if measure=='直径' else lengths[0]
        rho,area,concentration,conductivity,enthalpy,activation,k_surface = values
        absolute = number(temperature[0][0])+(273.15 if '°' in temperature[0][1] else 0)
        epsilon = number(porosity[0][0])/(100 if porosity[0][1] else 1)
        comparison,threshold = tolerance[0]
        tort,molar_mass,prefactor,limit = map(number,(tortuosity[0],mass[0],correlation[0],threshold))
        if not (min(radius,rho,area,concentration,conductivity,activation,k_surface,absolute,molar_mass,prefactor)>0
                and 0<epsilon<1 and tort>=1 and 0<=limit<100):
            return None
        if ('吸热' in q and enthalpy<=0) or ('放热' in q and enthalpy>=0):
            return None
        pore_m = 4*epsilon/(rho*area)
        knudsen = prefactor*(100*pore_m)*math.sqrt(absolute/molar_mass)
        effective = epsilon*knudsen*1e-4/tort
        if not 0<pore_m<2*radius or not 0<effective<math.inf:
            return None
        delta = enthalpy*effective*concentration/conductivity
        endpoint = absolute-delta
        if endpoint<=0 or not math.isfinite(endpoint):
            return None
        phi = radius*math.sqrt(k_surface/effective)
        eta = sphere({'phi':str(phi)}).values['eta']
        # 1/T_s - 1/(T_s-delta), written without subtracting close reciprocals.
        relative_change = math.expm1(-activation*delta/(GAS_CONSTANT*absolute*endpoint))
        if not math.isfinite(relative_change):
            return None
    except (ValueError,ArithmeticError):
        return None

    direction = '冷却' if delta>0 else '升温' if delta<0 else '温差'
    change_percent = abs(relative_change)*100
    certified = change_percent<limit if comparison=='小于' else change_percent<=limit
    judgement = ('按此上界可以保证给定容差。' if certified
                 else '此上界无法保证给定容差。等温有效因子仅供估算，真实变化大小须解联立分布。')
    return (f'圆柱孔 d₀=4ε/(ρ_p S_g)={pore_m*100:.10g} cm。T_s={absolute:.10g} K，'
            f'D_K={knudsen:.10g} cm²/s，D_e=εD_K/τ={effective*1e4:.10g} cm²/s。'
            '令 r_A 为单位颗粒体积的正消耗率，稳态 D_e∇²C=r_A、λ_e∇²T=ΔH r_A。'
            '消去同一个源项，利用球心有限、表面 C=C_s 和 T=T_s，'
            '得 T−T_s=(ΔH D_e/λ_e)(C−C_s)。由 0≤C≤C_s，'
            f'{direction}量上界 |ΔH|D_e C_s/λ_e={abs(delta):.10g} K，极限温度 {endpoint:.10g} K。'
            f'等温用半径 {radius*100:.10g} cm 与表面本征 k_v，'
            f'φ_R=R√(k_v/D_e)={phi:.10g}，η_iso=3(φ_R cothφ_R−1)/φ_R²={eta:.10g}。'
            f'以极限温度作 Arrhenius 比，k_ext/k_s={1+relative_change:.10g}，'
            f'保守相对变化上界 {change_percent:.10g}%，指定容差 {limit:.10g}%。'+judgement)


def reynolds_drag_trials(d,particle_density,fluid_density,viscosity,gravity,regimes):
    """Solve each specified drag law and test its own Reynolds-number interval."""
    if not (d>0 and particle_density>fluid_density>0 and viscosity>0 and gravity>0):
        raise ValueError('需要静止流体中正密度差、直径、动力黏度及重力。')
    rhs=(4/3)*fluid_density*(particle_density-fluid_density)*gravity*d**3/viscosity**2
    if not (rhs>0 and math.isfinite(rhs)):
        raise ValueError('无量纲力平衡超出计算范围。')
    cases=[]
    for lower,lower_op,upper_op,upper,coefficient,exponent in regimes:
        if not (0<=lower<upper and coefficient>0 and 0<=exponent<2):
            raise ValueError('阻力关联式及适用范围不能解出有限速度。')
        re_number=(rhs/coefficient)**(1/(2-exponent))
        speed=re_number*viscosity/(fluid_density*d)
        if not (0<re_number<math.inf and 0<speed<math.inf):
            raise ValueError('速度或 Reynolds 数超出计算范围。')
        above=re_number>=lower if lower_op in ('<=','≤') else re_number>lower
        below=re_number<=upper if upper_op in ('<=','≤') else re_number<upper
        cases.append((re_number,speed,above and below))
    return rhs,cases


def minimum_fluidization_evidence(question):
    """Use the mass-weighted surface diameter and the stated Ergun bed conditions."""
    if (not re.search(r'(?:临界|初始|最小|起始)流化(?:速率|速度|气速)',question)
            or not re.search(r'质量分[数率]',question)
            or re.search(r'不同(?:颗粒)?密度|不同形状|运动黏度|运动粘度|忽略浮力|壁效应|'
                         r'带出速度|终端速度|床层膨胀|相对误差|算术平均|wen\s*[-–－]?\s*yu',question,re.I)):
        return None
    q = normalized_units(question)
    for old,new in ((r'\varphi','φ'),(r'\phi','φ'),(r'\varepsilon','ε'),(r'\epsilon','ε'),
                    (r'\rho','ρ'),(r'\mu','μ')):
        q = q.replace(old,new)
    q = re.sub(r'_\{([a-zA-Z]+)\}',r'_\1',q)
    q = q.replace('$','').replace(r'\(', '').replace(r'\)', '')
    tables = {}
    for line in q.splitlines():
        cells = [cell.strip() for cell in line.strip().strip('|').split('|')]
        if len(cells)<3:
            continue
        head = re.sub(r'\s+','',cells[0])
        size = re.fullmatch(r'(?:d_?p|粒径)(?:[×·*]10\^([+-]?\d+))?/('+LENGTH+r')',head,re.I)
        if size:
            if 'diameters' in tables:
                return None
            tables['diameters'] = (size,cells[1:])
        elif re.fullmatch(r'质量分[数率](?:/%|\(%\))?',head):
            if 'weights' in tables:
                return None
            tables['weights'] = ('%' in head,cells[1:])
    if tables.keys()!={'diameters','weights'}:
        return None
    size,d_cells = tables['diameters']
    weight_percent,w_cells = tables['weights']
    percent_marks = [cell.endswith('%') for cell in w_cells]
    if len(d_cells)!=len(w_cells) or (not weight_percent and any(percent_marks)!=all(percent_marks)):
        return None

    value = r'('+NUMBER+r')'
    assign = r'\s*(?:=|为|是|:)?\s*'
    end = r'(?=\s*(?:[,;。！？!?、/]|$))'
    shape = re.findall(r'(?:φ_?s|球形度|颗粒形状系数)'+assign+value+r'\s*(%?)'+end,q,re.I)
    void = re.findall(r'(?:ε_?mf|临界(?:流化)?空隙率|临界(?:流化)?孔隙率)'+assign+value+r'\s*(%?)'+end,q,re.I)
    density = r'\s*((?:kg|g)\s*/\s*(?:[cm]?m\s*\^?\s*3|mL|L))(?![A-Za-z0-9^])'
    particle = re.findall(r'(?:ρ_?p|颗粒(?:表观)?密度)'+assign+value+density,q,re.I)
    gas = re.findall(r'(?:ρ_?g?|气体(?:的)?密度|流体(?:的)?密度)'+assign+value+density,q,re.I)
    viscosity = re.findall(r'(?:μ|动力黏度|动力粘度|黏度|粘度)'+assign+value
                            +r'\s*((?:Pa|mPa)\s*[·⋅.*]\s*s)(?![A-Za-z0-9^])',q)
    gravity = re.findall(r'(?<![A-Za-z0-9_])g\s*=\s*'+value+r'\s*m\s*/\s*s\s*\^?\s*2',q)
    if any(len(items)!=1 for items in (shape,void,particle,gas,viscosity)) or len(gravity)>1:
        return None

    try:
        exponent = int(size[1] or '0')
        if abs(exponent)>15:
            return None
        scale = METERS[size[2].lower()]*10.**(-exponent)
        listed = [number(cell) for cell in d_cells]
        d_values = [value*scale for value in listed]
        w_values = [number(cell.rstrip('%').strip())/(100 if weight_percent or cell.endswith('%') else 1)
                    for cell in w_cells]
        total = math.fsum(w_values)
        phi,epsilon = [number(group[0][0])/(100 if group[0][1] else 1) for group in (shape,void)]
        rho_p,rho_g,mu = (number(group[0][0])*unit_basis(re.sub(r'[.⋅]','·',group[0][1]))[1]
                          for group in (particle,gas,viscosity))
        g = number(gravity[0]) if gravity else 9.81
        if not (min(d_values)>0 and min(w_values)>=0 and math.isclose(total,1,rel_tol=0,abs_tol=5e-4)
                and 0<phi<=1 and 0<epsilon<1 and rho_p>rho_g>0 and min(g,mu)>0):
            return None
        weight = [item/total for item in w_values]
        inverse_d = math.fsum(w/d for w,d in zip(weight,d_values))
        d32 = 1/inverse_d
        a,b = ergun_coefficients(mu,rho_g,phi*d32,epsilon)
        bed_load = (1-epsilon)*(rho_p-rho_g)*g
        velocity = 2*bed_load/(a+math.hypot(a,2*math.sqrt(b*bed_load)))
        recovered = a*velocity+b*velocity**2
        if not (velocity>0 and math.isclose(recovered,bed_load,rel_tol=1e-12)):
            return None
    except (ArithmeticError, KeyError, TypeError, ValueError):
        return None

    def tex_number(value, digits=7):
        mantissa,_,power = f'{value:.{digits}g}'.partition('e')
        return mantissa+(r'\times10^{'+str(int(power))+'}' if power else '')

    d_tex = r',\;'.join(tex_number(d) for d in d_values)
    w_tex = r',\;'.join(f'{w:.6g}' for w in weight)
    value = f'{velocity:.8g}'
    centimetres = f'{100*velocity:.8g}'
    return '\n'.join((
        '结论',
        f'临界流化空塔速度为 {value} m/s，即 {centimetres} cm/s。',
        '推导',
        '**1. 统一单位**',
        rf'\[\begin{{aligned}}d_i&=({d_tex})\,\mathrm{{m}}\\w_i&=({w_tex})\end{{aligned}}\]',
        rf'\[\begin{{aligned}}\rho_p&={rho_p:.8g}\ \mathrm{{kg/m^3}},\quad \rho_g={rho_g:.8g}\ \mathrm{{kg/m^3}}\\'
        rf'\mu&={tex_number(mu)}\ \mathrm{{Pa\cdot s}},\quad \varepsilon_{{mf}}={epsilon:.8g},\quad \phi_s={phi:.8g}\end{{aligned}}\]',
        '**2. 求表面积当量平均粒径**',
        '同一种催化剂采用同一颗粒密度，用质量分率计算调和平均。',
        rf'\[\begin{{aligned}}\frac{{1}}{{d_{{32}}}}&=\sum_i\frac{{w_i}}{{d_i}}'
        rf'=\frac{{{weight[0]:.6g}}}{{{tex_number(d_values[0])}}}+\cdots'
        rf'+\frac{{{weight[-1]:.6g}}}{{{tex_number(d_values[-1])}}}={tex_number(inverse_d)}\,\mathrm{{m^{{-1}}}}\\'
        rf'd_{{32}}&={tex_number(d32)}\,\mathrm{{m}}\end{{aligned}}\]',
        '**3. 令 Ergun 压降等于床层有效重量**',
        rf'使用题给球形度和临界空隙率，取重力加速度 {g:.8g} m/s²。',
        r'\[\frac{150\mu(1-\varepsilon_{mf})^2}{(\phi_s d_{32})^2\varepsilon_{mf}^3}u_{mf}'
        r'+\frac{1.75\rho_g(1-\varepsilon_{mf})}{\phi_s d_{32}\varepsilon_{mf}^3}u_{mf}^2'
        r'=(1-\varepsilon_{mf})(\rho_p-\rho_g)g.\]',
        '记速度的一次、二次项系数为 $a$、$b$，右侧为 $G$，代入题给数值。',
        rf'\[({tex_number(a)})u_{{mf}}+({tex_number(b)})u_{{mf}}^2={tex_number(bed_load)}.\]',
        '取二次方程的正根，线性项和二次项都保留。',
        rf'\[u_{{mf}}=\frac{{2G}}{{a+\sqrt{{a^2+4bG}}}}={value}\,\mathrm{{m/s}}'
        rf'={centimetres}\,\mathrm{{cm/s}}.\]',
        '复核',
        f'质量分率总和为 {total:.8g}。把速度代回 Ergun 式得到 {recovered:.8g} Pa/m，与床层有效重量对应的压降一致。',
        '依据 [V9.2-08] 反应工程9.2.pdf PDF 第 8 页。',
    ))


def fluidized_bed_height_evidence(question):
    """Use terminal force balance and the distinct operating-Re bed correlations."""
    if not all(word in question for word in ('流化床','球形','浓相','稀相','动力','操作')):
        return None
    if re.search(r'非球形|运动黏度|运动粘度|受限沉降|忽略浮力|壁效应显著|多种颗粒|非均匀粒径',question):
        return None
    q = re.sub(r'(\bRe)([⁺⁻⁰¹²³⁴⁵⁶⁷⁸⁹]+(?:[·.][⁰¹²³⁴⁵⁶⁷⁸⁹]+)?)',
               lambda match:match[1]+'^'+normalize_numeric_text(match[2]).replace('·','.'),
               question,flags=re.I)
    q = normalized_units(q)
    compact = re.sub(r'\s+','',q).lower()
    if not (re.search(r'ε_?f=\(u/u_?t\)\^\(1/n\)',compact)
            and re.search(r'ar=ρ\(ρ_?p-ρ\)gd_?p\^?3/μ\^?2(?=[,;。!?]|$)',compact)):
        return None

    value = r'('+NUMBER+r')'
    end = r'(?=\s*[,;。！？!?、]|$)'
    equal = r'\s*(?:=|为|是|:)?\s*'
    labels = (
        (r'塔径(?:\s*d_?t)?|d_?t','m'),
        (r'(?:起始|初始|静)床高(?:\s*l_?0)?','m'),
        (r'操作空塔气速(?:\s*u)?|(?<![A-Za-z_])u','m/s'),
        (r'颗粒直径(?:\s*d_?p)?|d_?p','m'),
        (r'颗粒密度|(?<!气体|流体)密度|ρ_?p','kg/m^3'),
        (r'气体密度|流体密度|ρ_?g','kg/m^3'),
        (r'动力黏度|动力粘度|μ(?=\s*[:=])','Pa·s'),
        (r'(?<![A-Za-z_])g','m/s^2'),
    )
    values = []
    for label,basis in labels:
        data = re.findall(r'(?<![A-Za-z0-9_])(?:'+label+')'+equal+r'('+NUMBER+r'[^,;。！？!?、\n]*)',q,re.I)
        if len(data)!=1:
            return None
        group = quantity_product(data[0])
        if group is None or group[0]!=unit_basis(basis)[0] or group[1]<=0:
            return None
        values.append(group[1])
    epsilon_start = re.findall(r'(?:孔隙率|空隙率|ε_?(?:mf|0))'+equal+value+r'\s*(%?)'+end,q)
    terminal_re = r're_?t'
    bounds = r'(?:(?<![a-z\d.])'+value+r'\s*(<=|≤|<)\s*)?'
    drag = re.findall(bounds+terminal_re+r'\s*(<=|≤|<)\s*'+value+
                      r'\s*(?:时\s*)?(?:用|取|采用)\s*(?:c_?d\s*=\s*)?'+value+
                      r'\s*/\s*(√\s*'+terminal_re+'|'+terminal_re+r')'+end,q,re.I)
    base = value+r'\s*(<=|≤|<)\s*re\s*(<=|≤|<)\s*'+value
    expansion = re.findall(base+r'\s*时\s*n\s*=\s*\(\s*'+value+r'\s*\+\s*'+value+
                           r'\s*\*?\s*d_?p\s*/\s*d_?t\s*\)\s*re\s*\^\s*\(?'+value+r'\)?'+end,q,re.I)
    dilute = re.findall(r'l_?2\s*/\s*l_?0\s*=\s*'+value+r'\s*\*?\s*re\s*\^\s*\(?'+value+
                        r'\)?\s*\*?\s*ar\s*\^\s*\(?'+value+r'\)?'+end,q,re.I)
    if not drag or any(len(items)!=1 for items in (epsilon_start,expansion,dilute)):
        return None

    try:
        tower,start,u,d,particle,gas,mu,g = values
        void = number(epsilon_start[0][0])/(100 if epsilon_start[0][1] else 1)
        if not (0<void<1 and d<tower):
            return None
        regimes = [(number(lo or '0'),lo_op or '≤',hi_op,number(hi),number(c),.5 if '√' in law else 1)
                   for lo,lo_op,hi_op,hi,c,law in drag]
        rhs,trials = reynolds_drag_trials(d,particle,gas,mu,g,regimes)
        valid = [(re_t,u_t) for re_t,u_t,accepted in trials if accepted]
        if len(valid)!=1:
            return None
        re_t,u_t = valid[0]
        re_op = gas*u*d/mu
        lo,lo_op,hi_op,hi,coefficient_a,coefficient_b,exponent = expansion[0]
        below = re_op<number(lo) or (lo_op=='<' and re_op==number(lo))
        above = re_op>number(hi) or (hi_op=='<' and re_op==number(hi))
        if below or above or not 0<u<u_t:
            return None
        ar = .75*rhs
        normalizer,num_power,ar_power = map(number,dilute[0])
        if normalizer<=0:
            return None
        n = (number(coefficient_a)+number(coefficient_b)*d/tower)*re_op**number(exponent)
        if n<=0:
            return None
        expanded_void = (u/u_t)**(1/n)
        if not void<=expanded_void<1:
            return None
        height = start*(1-void)/(1-expanded_void)
        tail = start*normalizer*re_op**num_power*ar**ar_power
        if not all(map(math.isfinite,(height,tail,n,expanded_void))):
            return None
    except (ValueError,ArithmeticError):
        return None
    branches = '；'.join(
        f'Re_t 候选 {reynolds:.10g} '+('符合关联式' if admissible else '超出关联式区间')
        for reynolds,_,admissible in trials
    )
    return (f'先把粒径和动力黏度换到米及 Pa·s，Ar={ar:.10g}。由单球力衡算 C_D Re_t²=4Ar/3。'
            f'{branches}。得到 Re_t={re_t:.10g}、u_t={u_t:.10g} m/s。'
            f'床膨胀用操作 Re={re_op:.10g}，与终速的 Re_t 分开。按题给区间，'
            f'n={n:.10g}，ε_f=(u/u_t)^(1/n)={expanded_void:.10g}。'
            f'固相体积守恒 (1−ε₀)L₀=(1−ε_f)L_f，得 L_f={height:.10g} m。'
            f'稀相关联式也用操作 Re，L_2={tail:.10g} m。')


def three_phase_bed_evidence(question):
    """Close the three-phase bubble model on a shared bubble-volume basis."""
    q=normalize_numeric_text(question)
    if not (all(term in q for term in ('流化床','气泡总容积','云层','乳化相','一级','转化率'))
            and re.search(r'气泡(?:相)?(?:按|作|为)平推',q)
            and re.search(r'云层和乳化相(?:局部)?准稳态|云层与乳化相(?:局部)?准稳态',q)
            and re.search(r'γ_?b\s*k[^。;]{0,16}γ_?c\s*k[^。;]{0,16}γ_?e\s*k',q)):
        return None
    if re.search(r'云层有轴向|乳化相有轴向|逆向传质|压降|气泡全混|不同速率常数|非一级|侧线进料|非恒稳态',q):
        return None
    value=r'('+NUMBER+r')'
    delim=r'(?=\s*(?:[,;。！？!?、]|$))'
    equation=r'\s*(?:=|为|是)?\s*'
    inverse_time=r'\s*'+TIME+r'\s*\^?\s*-1(?!\d)'
    kinetics=[re.findall(r'(?<![a-z\d_])'+name+equation+value+inverse_time+delim,q)
              for name in (r'k',r'k_?bc',r'k_?ce')]
    fractions=[re.findall(r'γ_?'+phase+equation+value+r'\s*(%?)'+delim,q) for phase in 'bce']
    speed=re.findall(r'(?:泡速|气泡速度(?:\s*u_?b)?|u_?b)'+equation+value+r'\s*('+LENGTH+r')\s*/\s*'+TIME+delim,q)
    height=re.findall(r'浓相高度(?:\s*l_?f)?'+equation+value+r'\s*('+LENGTH+r')'+delim,q)
    if any(len(items)!=1 for items in (*kinetics,*fractions,speed,height)):
        return None
    try:
        k,kbc,kce=[number(items[0][0])/TIME_IN_SECONDS[items[0][1]] for items in kinetics]
        a_b,a_c,a_e=[k*number(items[0][0])/(100 if items[0][1] else 1) for items in fractions]
        speed_value,speed_length,speed_time=speed[0]
        height_value,height_length=height[0]
        velocity=number(speed_value)*METERS[speed_length]/TIME_IN_SECONDS[speed_time]
        length=number(height_value)*METERS[height_length]
        if min(k,kbc,kce,velocity,length)<=0 or min(a_b,a_c,a_e)<0:
            return None
        shell=kce*(a_e/(kce+a_e))
        g_c=a_c+shell
        branch=kbc*(g_c/(kbc+g_c))
        result=a_b+branch
        c_c=kbc/(kbc+g_c)
        c_e=c_c*kce/(kce+a_e)
        if not math.isclose(result,a_b+a_c*c_c+a_e*c_e,rel_tol=3e-12):
            return None
        tau=length/velocity
        conversion=-math.expm1(-result*tau)
        infinite_cloud=a_c+a_e
        limit=a_b+kbc*(infinite_cloud/(kbc+infinite_cloud))
        x_limit=-math.expm1(-limit*tau)
        if not 0<=c_e<=c_c<=1 or not 0<=conversion<=x_limit<=1:
            return None
    except (ArithmeticError,ValueError):
        return None
    return ('以气泡总体积为统一基准，记 a_i=γ_i k。保留气泡平推轴向通量。'
            '气泡衡算 −u_b dC_b/dz=a_b C_b+K_bc(C_b−C_c)。'
            '云层准稳态 K_bc(C_b−C_c)=a_c C_c+K_ce(C_c−C_e)。'
            '乳化相准稳态 K_ce(C_c−C_e)=a_e C_e。'
            f'乳化支路的串联消耗 G_e=K_ce a_e/(K_ce+a_e)={shell:.10g} s⁻¹。'
            f'云层的并联消耗 G_c=a_c+G_e={g_c:.10g} s⁻¹，'
            f'接上气泡到云层的传质后 K_eff=a_b+K_bcG_c/(K_bc+G_c)={result:.10g} s⁻¹。'
            f'回代 C_c/C_b={c_c:.10g}、C_e/C_b={c_e:.10g}，三相消耗之和闭合。'
            f'以 L/u_b={tau:.10g} s 得 X=1−exp(−K_eff L/u_b)={conversion:.10g}。'
            f'只让 K_ce→∞ 时 C_e→C_c、G_e→a_e，得到 K_eff,∞={limit:.10g} s⁻¹、X_∞={x_limit:.10g}。'
            '气泡到云层的有限传质以及各相反应动力学仍影响总消耗。')


def terminal_velocity_evidence(question):
    q=normalize_numeric_text(question)
    if not (re.search(r'终端(?:沉降)?速度|自由沉降|逸出速度',q) and '球形' in q
            and '静止' in q and '投影面积' in q):
        return None
    if re.search(r'非球形|密集|受限沉降|滑移修正|壁效应显著|床层空隙率|运动黏度|运动粘度',q):
        return None
    interval=r'(?:(?<![\w.])('+NUMBER+r')\s*(<=|≤|<)\s*)?re\s*(<=|≤|<)\s*('+NUMBER+r')'
    law=r'\s*(?:时)?\s*(?:用|取|采用)\s*c_?d\s*=\s*('+NUMBER+r')'
    power=r'(?:\s*/\s*(√\s*re|sqrt\s*\(\s*re\s*\)|re)(?:\s*\^\s*('+NUMBER+r'))?)?'
    laws=re.findall(interval+law+power+r'(?=\s*(?:[,;。]|$))',q)
    if not laws or len(laws)!=len(re.findall(r'c_?d\s*=',q)):
        return None
    patterns=(
        r'(?:颗粒密度|固体密度|ρ_?p)\s*(?:为|=|:)?\s*('+NUMBER+r')\s*kg\s*/\s*m\^?3',
        r'(?:空气密度|流体密度|气体密度|ρ_?[fg])\s*(?:为|=|:)?\s*('+NUMBER+r')\s*kg\s*/\s*m\^?3',
        r'(?:黏度|粘度|μ)\s*(?:为|=|:)?\s*('+NUMBER+r')\s*pa\s*[·*]\s*s(?![a-z])',
        r'(?<![a-z\d])g\s*(?:为|=|:)\s*('+NUMBER+r')\s*m\s*/\s*s\^?2',
    )
    fields=[re.findall(pattern,q) for pattern in patterns]
    if any(len(field)!=1 for field in fields):
        return None
    try:
        sizes=particle_sizes(q)
        if not sizes or len(sizes[1])!=1:
            return None
        measure,lengths=sizes
        diameter=lengths[0]*(2 if measure=='半径' else 1)
        regimes=[]
        for lower,lower_op,upper_op,upper,coefficient,symbol,exponent in laws:
            if symbol and symbol!='re' and exponent:
                return None
            power_value=number(exponent) if exponent else (1 if symbol=='re' else .5 if symbol else 0)
            regimes.append((number(lower or '0'),lower_op or '≤',upper_op,number(upper),
                            number(coefficient),power_value))
        density_p,density_f,viscosity,gravity=(number(field[0]) for field in fields)
        rhs,cases=reynolds_drag_trials(diameter,density_p,density_f,viscosity,gravity,regimes)
    except (ValueError,ArithmeticError):
        return None
    results=[]
    for i,(re_number,speed,valid) in enumerate(cases,1):
        applicability='符合题给区间' if valid else '超出题给区间'
        results.append(f'关联式 {i} 得 Re={re_number:.10g}、u={speed:.10g} m/s，{applicability}')
    count=sum(valid for _,_,valid in cases)
    if count!=1:
        results.append(f'共有 {count} 个适用根，需说明关联式的范围或选择依据')
    return (f'球径 d={diameter:.10g} m。重力减浮力等于阻力，'
            '由 (ρ_p−ρ)gπd³/6=C_Dρu²πd²/8、Re=ρud/μ，'
            f'得 C_D Re²=4ρ(ρ_p−ρ)gd³/(3μ²)={rhs:.10g}。'
            '逐区间代入 C_D=a·Re^(−b)，解 Re 后检查所用区间。'
            + '；'.join(results)+'。')
