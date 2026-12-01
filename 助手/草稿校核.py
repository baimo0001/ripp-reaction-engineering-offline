from decimal import Decimal
from fractions import Fraction
import math
import re
import unicodedata

from 数值工具 import CALCULATION, NUMBER, TIME, TIME_IN_SECONDS, calculate


CITATION = re.compile(r'\[(?:[PVT]\d[\w.\-]*|M\d+|R-[A-Z]+|\d{3})\]', re.I)
COMPARISON = r'\\approx(?![a-zA-Z])|≈|(?<![<>!])=(?!=)'
CLAIM = re.compile(r'\s*('+COMPARISON+r')\s*('+NUMBER+r')\s*(%?)(?![.a-z0-9_+*/^\-])',re.I)


MATH_SPAN = re.compile(r'\$\$(.+?)\$\$|\$(.+?)\$|\\\((.+?)\\\)|\\\[(.+?)\\\]')
UNIT_ATOM = r'(?:kmol|mmol|mol|MPa|kPa|mPa|Pa|kJ|kW|kg|分钟|小时|秒|min|nm|μm|um|mm|cm|mL|ml|m|L|l|s|h|J|W|g|K|°C)(?:\s*\^?[+-]?\d+)?'
UNIT_PRODUCT = UNIT_ATOM + r'(?:\s*[·⋅*]\s*'+UNIT_ATOM+r')*'
UNIT_TERM = r'(?:'+UNIT_PRODUCT+r'|\('+UNIT_PRODUCT+r'\))'
PLAIN_NUMBER = re.compile(r'((?i:'+NUMBER+r'))\s*(%|'+UNIT_TERM+r'(?:\s*/\s*'+UNIT_TERM+r')?)?')
LATEX_FRACTION = re.compile(r'\\(?:d?frac|tfrac)\{([^{}]+)\}\{([^{}]+)\}')
LATEX_RADICAL = re.compile(r'\\sqrt\s*\{([^{}]+)\}')
RADICAL_TOKEN = re.compile(r'(?<![A-Za-z])(?:\\sqrt|sqrt|√)(?![A-Za-z])')
RADICAL_OPEN = re.compile(r'\s*'+RADICAL_TOKEN.pattern+r'(?=\s*\()')
REACTION_ARROW = re.compile(r'→|⇌|↔|⇄|<=>|<->|->|\\(?:longrightarrow|rightarrow|rightleftharpoons|to)(?![A-Za-z])')
REACTION_COEFFICIENT = r'(?:[0-9]+/[0-9]+|[0-9]+(?:\.[0-9]+)?|\.[0-9]+)'
REACTION_TERM = r'(?:('+REACTION_COEFFICIENT+r')\s*)?([A-Z])'
REACTION_SIDE = r'(?:(?:'+REACTION_COEFFICIENT+r')\s*)?[A-Z]'
REACTION_SIDE += r'(?:\s*\+\s*'+REACTION_SIDE+r')*'
REACTION_EXPRESSION = re.compile(r'(?<![A-Za-z0-9_*+./])('+REACTION_SIDE+r')\s*(?:'+REACTION_ARROW.pattern+r')\s*('+REACTION_SIDE+r')(?![A-Za-z0-9_*+/]|\.\d|\s*\+)')
DISPLAY_LABEL = re.compile(r'(?:\\[A-Za-z]+|[A-Za-zΑ-ω][A-Za-z0-9]*)(?:_\{?[A-Za-z0-9]+\}?)?')
OPEN_PAREN = re.compile(r'\s*\(')
PARENTHESES = re.compile(r'[()]')
UNIT_POWER = re.compile(r'([A-Za-zμ]+|分钟|小时|秒)(?:\s*\^?\s*([+-]?\d+))?')
UNIT_DIMENSIONS = {
    **dict.fromkeys(('mol','mmol','kmol'), {'物质的量':1}),
    **dict.fromkeys(('s','min','h','秒','分钟','小时'), {'时间':1}),
    **dict.fromkeys(('m','cm','mm','nm','μm','um'), {'长度':1}),
    **dict.fromkeys(('L','l','mL','ml'), {'长度':3}),
    **dict.fromkeys(('g','kg'), {'质量':1}),
    **dict.fromkeys(('Pa','kPa','mPa','MPa'), {'质量':1,'长度':-1,'时间':-2}),
    **dict.fromkeys(('J','kJ'), {'质量':1,'长度':2,'时间':-2}),
    **dict.fromkeys(('W','kW'), {'质量':1,'长度':2,'时间':-3}),
    'K': {'温度':1},
}
UNIT_SCALE = {
    'kmol':1000, 'mmol':.001, 'min':60, 'h':3600, '分钟':60, '小时':3600,
    'cm':.01, 'mm':.001, 'nm':1e-9, 'μm':1e-6, 'um':1e-6, 'L':.001, 'l':.001, 'mL':1e-6, 'ml':1e-6,
    'g':.001, 'kPa':1000, 'mPa':.001, 'MPa':1e6, 'kJ':1000, 'kW':1000,
}


def normalized_units(text):
    text = re.sub(r'\\(?:mathrm|text)\{([^{}]+)\}', r'\1', text)
    text = re.sub(r'\\(?:left|right|,|\s)', ' ', text)
    text = text.replace(r'\%', '%').replace(r'\cdot','·').replace(r'\times','×')
    text = re.sub(r'\\mu\s*m\b','μm',text)
    text = re.sub(r'10([⁺⁻⁰¹²³⁴⁵⁶⁷⁸⁹]+)',r'10^\1',text)
    text = unicodedata.normalize('NFKC',text).replace('−','-').strip()
    text = re.sub(r'\^\{([+-]?\d+)\}', r'^\1', text)
    return re.sub(r'('+NUMBER+r')\s*[×·*]\s*10\s*\^\s*([+-]?\d+)(?![.\d])',
                  r'\1e\2',text)


def add_dimensions(total, contribution, exponent):
    for dimension, power in contribution.items():
        total[dimension] = total.get(dimension,0)+power*exponent


def unit_basis(units):
    if not units or units == '%':
        return None
    total, scale = {}, 1
    for index, term in enumerate(units.split('/')):
        for atom in re.split(r'[·⋅*]',term.strip().removeprefix('(').removesuffix(')')):
            item = UNIT_POWER.fullmatch(atom.strip())
            if not item or item[1] not in UNIT_DIMENSIONS:
                return None
            exponent = int(item[2] or 1)*(1 if index==0 else -1)
            if abs(exponent)>12:
                return None
            add_dimensions(total,UNIT_DIMENSIONS[item[1]],exponent)
            scale *= UNIT_SCALE.get(item[1],1)**exponent
    return {name:power for name,power in total.items() if power}, scale


def parenthesized_factor(expression, offset):
    opening = OPEN_PAREN.match(expression, offset)
    if not opening:
        return None
    depth = 1
    for mark in PARENTHESES.finditer(expression, opening.end()):
        depth += 1 if mark[0] == '(' else -1
        if depth == 0:
            return expression[opening.end():mark.start()], mark.end()
    return None


def quantity_product(text):
    """Evaluate an explicit product of quantities, with dimensional cancellation."""
    def product(expression,depth):
        if depth>4:
            return None
        dimensions,value,power,offset,typed={},1,1,0,False
        while True:
            radical = RADICAL_OPEN.match(expression,offset)
            group=parenthesized_factor(expression,radical.end() if radical else offset)
            if group:
                inside,offset=group
                factor=product(inside,depth+1)
                if factor is None:
                    return None
                basis,quantity,explicit=factor
                if radical:
                    if quantity<0 or any(power%2 for power in basis.values()):
                        return None
                    basis = {dimension:power//2 for dimension,power in basis.items()}
                    quantity = math.sqrt(quantity)
            else:
                quantity_match=PLAIN_NUMBER.match(expression,offset)
                if not quantity_match:
                    return None
                literal,units=quantity_match.groups()
                explicit=bool(units and units!='%')
                unit=unit_basis(units) if explicit else ({},.01 if units=='%' else 1)
                if unit is None:
                    return None
                basis,scale=unit
                quantity=float(literal)*scale
                offset=quantity_match.end()
            if not math.isfinite(quantity) or (power==-1 and not quantity):
                return None
            value=value*quantity if power==1 else value/quantity
            add_dimensions(dimensions,basis,power)
            typed=typed or explicit
            tail=expression[offset:]
            if not tail.strip():
                return {key:power for key,power in dimensions.items() if power},value,typed
            if power == 1 and RADICAL_OPEN.match(expression,offset):
                continue
            operation=re.match(r'\s*([×·*÷/])\s*',tail)
            if not operation:
                return None
            power=-1 if operation[1] in ('÷','/') else 1
            offset+=operation.end()

    expression=normalized_units(text)
    for _ in range(4):
        expanded=LATEX_FRACTION.sub(r'((\1)/(\2))',expression)
        expanded=LATEX_RADICAL.sub(r' sqrt(\1)',expanded)
        if expanded==expression:
            break
        expression=expanded
    result=product(expression,0)
    if result and result[2] and math.isfinite(result[1]):
        return result[:2]
    return None


def matches_precision(actual, literal, scale=1, approximate=False):
    """Check displayed rounding, including negligible truncation in an approximation."""
    exponent = Decimal(literal).as_tuple().exponent
    claimed = float(literal)*scale
    if not (-324 <= exponent <= 308 and math.isfinite(claimed)):
        return False
    last_digit = (10.0**exponent)*scale
    if math.isclose(actual, claimed, abs_tol=.50001*last_digit, rel_tol=1e-10):
        return True
    # The last digit of a clearly marked approximation can be truncated toward zero.
    error = abs(actual)-abs(claimed)
    return (approximate and math.copysign(1,actual)==math.copysign(1,claimed)
            and 0 <= error <= min(1.00001*last_digit, .0001*abs(actual)))


def numeric_expression(text):
    text = text.strip().replace(r'\left', '').replace(r'\right', '').replace(r'\%', '%')
    text = re.sub(r'\\(?:times|cdot)(?![a-zA-Z])|[×·]', '*', text)
    text = re.sub(r'\\div(?![a-zA-Z])|÷', '/', text)
    text = re.sub(r'\\(ln|exp|sqrt)\b', r'\1', text)
    # Reduce nested fractions from the inside out before interpreting powers.
    for _ in range(12):
        converted = LATEX_FRACTION.sub(r'((\1)/(\2))', text)
        converted = re.sub(r'\^\{([^{}]+)\}', r'^(\1)', converted)
        converted = re.sub(r'sqrt\{([^{}]+)\}', r'sqrt(\1)', converted)
        if converted == text:
            break
        text = converted
    text = re.sub(r'('+NUMBER+r')\s*%', r'(\1/100)', text, flags=re.I)
    # Adjacent grouped expressions in a substitution imply multiplication.
    text = re.sub(r'(?<=\))\s*(?=\()', '*', text)
    return re.sub(r'(?<![A-Za-z0-9_.])('+NUMBER+r')\s*(?=\([^()]*[+*/^−-])',r'\1*',text)


def check_plain_equations(text):
    """Re-evaluate a whole unitless expression paired with a number and optional unit."""
    spans = [m[m.lastindex] for m in MATH_SPAN.finditer(text)]
    if not spans:
        spans = re.split(r'[。；;，]', text)
    checks, issues = [], []
    for span in spans:
        parts = re.split('('+COMPARISON+')', span)
        for lhs, operator, rhs in zip(parts[::2], parts[1::2], parts[2::2]):
            approximate = operator != '='
            suffix = re.sub(r'\s*\(\s*(?:无量纲|无单位|dimensionless)\s*\)\s*$', '', normalized_units(rhs))
            claim = PLAIN_NUMBER.fullmatch(suffix)
            if not claim:
                continue
            without_intro = re.sub(r'^\s*(?:由|代入得|计算得|换算得|复算为|因而|所以|因此|故)\s*[:：]?\s*', '', lhs)
            expected = unit_basis(claim[2])
            if expected is not None:
                used = quantity_product(without_intro)
                if used is not None and used[0] != expected[0]:
                    issues.append(f'量纲冲突：{lhs.strip()} 与 {rhs.strip()} 的时间、体积或物质的量基准不同')
                elif used is not None:
                    actual = used[1]/expected[1]
                    checks.append(f'{lhs.strip()} = {actual:.9g} {claim[2]}')
                    if not matches_precision(actual,claim[1],approximate=approximate):
                        issues.append(f'带单位数值复算冲突：按 {claim[2]} 复算得 {actual:.9g}，草稿写为 {claim[1]}')
            elif RADICAL_TOKEN.search(without_intro):
                used = quantity_product(without_intro)
                if used is not None and not used[0]:
                    actual = used[1]
                    scale = .01 if claim[2] == '%' else 1
                    checks.append(f'{lhs.strip()} = {actual:.9g}')
                    if not matches_precision(actual,claim[1],scale,approximate):
                        issues.append(f'带单位根式复算冲突：约去单位后为 {actual:.9g}，草稿写为 {rhs.strip()}')
            expression = numeric_expression(without_intro)
            if not re.search(r'\d',expression):
                continue
            try:
                actual = calculate(expression)
            except (ValueError, ArithmeticError):
                continue
            checks.append(f'{expression} = {actual:.9g}')
            if not matches_precision(actual, claim[1], .01 if claim[2] == '%' else 1, approximate):
                issues.append(f'数值等式冲突：{lhs.strip()} 的复算值为 {actual:.9g}，草稿写为 {rhs.strip()}')
    return checks, issues


def adjacent_radical_issues(lines):
    """Compare successive, explicitly labelled radical substitutions in a proof."""
    previous = None
    issues = []
    for line in lines:
        equation = re.fullmatch(r'\$\$(.+?)\$\$|\\\[(.+?)\\\]',line.strip())
        if not equation:
            previous = None
            continue
        span = normalized_units(equation[equation.lastindex])
        parts = re.split(COMPARISON,span,maxsplit=1)
        label = parts[0].strip()
        if len(parts)!=2 or not DISPLAY_LABEL.fullmatch(label) or not RADICAL_TOKEN.search(parts[1]):
            previous = None
            continue
        result = quantity_product(parts[1])
        if previous and previous[0]==label and result is not None:
            old_units,old_value = previous[1]
            units,value = result
            if units!=old_units:
                issues.append(f'{label} 的相邻两个根式量纲冲突。')
            elif not math.isclose(old_value,value,rel_tol=.02,abs_tol=1e-14):
                issues.append(f'{label} 的带单位的根式在相邻两式中不等。按同一单位为 {old_value:.8g} 和 {value:.8g}。')
        previous = (label,result) if result is not None else None
    return issues


def unfinished_line(text, following=''):
    delimiters=re.findall(r'(?<!\\)\${1,2}',text)
    if any(delimiters.count(marker)%2 for marker in ('$','$$')):
        return True
    if any(text.count(opening)!=text.count(closing) for opening,closing in
           ((r'\(',r'\)'),(r'\[',r'\]'))):
        return True
    if text.rstrip().endswith(('：',':')) and MATH_SPAN.fullmatch(following.strip()):
        return False
    end=text.rstrip().rstrip('。；,，:：.!！')
    return bool(re.search(r'(?:[=≈×÷/→]|等于|因此|所以|分别为|代入得|整理得|'
                          r'(?:密度|速率|流量|浓度|温度|压力|系数|方差|时间|体积|转化率|'
                          r'分率|结果|结论|表达式|值)(?:为|是))$',end))


def review_line(text, citations, following=''):
    """Recompute explicit arithmetic and flag contradictions on the same line."""
    checks, warnings = [], []
    output = []
    cursor = 0
    for marker in CALCULATION.finditer(text):
        output.append(text[cursor:marker.start()])
        expression = marker[1].strip()
        cursor = marker.end()
        try:
            value = calculate(numeric_expression(expression))
        except (ArithmeticError, ValueError):
            output.append(f'〔算式未通过：{expression}〕')
            warnings.append('存在无法计算的算式')
            continue
        checks.append(f'{expression} = {value:.9g}')
        suffix = text[cursor:]
        decorations = re.match(r'\s*(%)?\s*\$*', suffix)
        start = decorations.end()
        actual = value*(0.01 if decorations[1] else 1)
        output.append(f'{value:.9g}')
        claim = CLAIM.match(suffix, start)
        while claim:
            if re.match(r'\s*(?:[+\-−*/^×÷]|\\cdot|\\times)', suffix[claim.end():]):
                break
            operator, amount, percent = claim.groups()
            scale = 0.01 if percent else 1
            if not matches_precision(actual, amount, scale, approximate=operator!='='):
                output.append(suffix[:start] + '〔原草稿另列的数值与本机复算冲突〕')
                cursor += claim.end()
                warnings.append('草稿中的等号后数值与复算不一致')
                break
            start = claim.end()
            claim = CLAIM.match(suffix, start)
    output.append(text[cursor:])
    rendered = ''.join(output)
    if unfinished_line(text,following):
        warnings.append('推导句或算式疑似中途结束')
    if re.search(r'\[\[算\s*[：:]', rendered):
        warnings.append('存在未闭合或格式有误的算式标记')
    invalid = {match[0] for match in CITATION.finditer(rendered) if match[0] not in citations}
    if invalid:
        warnings.append('草稿含当前未引用的资料编号')
        rendered = CITATION.sub(lambda match: match[0] if match[0] in citations else '〔出处待核〕', rendered)
    plain_checks, plain_issues = check_plain_equations(CALCULATION.sub('〔已复算〕', text))
    checks.extend(plain_checks)
    warnings.extend(plain_issues)
    return rendered, checks, warnings


def conclusion_warning(rendered):
    """Recognize explicit withdrawals of the draft's own claim."""
    return bool(re.search(r'修正(?:后的)?结论\s*[：:]|原推导中误认为|此步推导有误|'
                          r'为满足输出格式[，,]\s*(?:我们|我)?(?:假设题目要求|选择\s*[\d.]+\s*倍)|'
                          r'(?:我在上一步|此前给出的|我前面(?:的)?)(?:计算|推导|判断|结论)有误|'
                          r'(?:此处|本题|上述)(?:公式|计算结果|推导)与[^。！？\n]{0,20}(?<!不)矛盾[，,]\s*(?:采信|改用|采用)', rendered))


def fixed_bed_conclusion_issues(evidence, conclusion):
    """Compare dimensionless fixed-bed claims to the independent calculation."""
    reference = next((item for item in evidence if 'η k τ=∫' in item),None)
    if reference is None:
        return []
    text = normalized_units(conclusion)
    quantities = (
        ('ε_A=y_A0δ_A',r'(?:\\epsilon|\\varepsilon|ε)_\{?[aA]\}?','气体膨胀因子'),
        ('所以 η',r'(?:\\eta|η)','颗粒有效因子'),
    )
    issues = []
    for local_label,draft_label,description in quantities:
        measured = re.search(re.escape(local_label)+'=('+NUMBER+r')',reference)
        if not measured:
            continue
        expected = float(measured[1])
        for claim in re.finditer(draft_label+CLAIM.pattern,text,re.I):
            relation,literal,percent = claim.groups()
            scale = .01 if percent else 1
            if not (matches_precision(expected,literal,scale,relation!='=')
                    or math.isclose(expected,float(literal)*scale,rel_tol=.005,abs_tol=2e-10)):
                issues.append(f'{description}的结论与独立复算 {expected:.8g} 冲突。')
                break
    return issues


def reversible_conclusion_issues(evidence, conclusion):
    """Check the individually reported coefficients, including time-unit conversion."""
    concentration_law = 'dX/dt=k_f(1−X)−k_r(β+X)'
    pressure_law = 'm=k_f+νk_r'
    reference = next((item for item in evidence if concentration_law in item or pressure_law in item),None)
    if reference is None:
        return []
    forward_label = 'k_f' if pressure_law in reference else '/(1+β)'
    text = normalized_units(conclusion)
    reference = normalized_units(reference)
    inverse_time = r'\s*'+TIME+r'\s*\^?\s*-1(?![.\d])'
    quantities = (
        (forward_label, r'k_\{?f\}?', '正向速率常数'),
        ('k_r', r'k_\{?r\}?', '逆向速率常数'),
    )
    issues = []
    for local_label, draft_label, description in quantities:
        measured = re.search(re.escape(local_label)+'=('+NUMBER+r')'+inverse_time,reference)
        if not measured:
            continue
        expected_si = float(measured[1])/TIME_IN_SECONDS[measured[2]]
        pattern = draft_label + r'\s*('+COMPARISON+r')\s*('+NUMBER+r')' + inverse_time
        for claim in re.finditer(pattern,text):
            relation,literal,unit = claim.groups()
            expected = expected_si*TIME_IN_SECONDS[unit]
            if not (matches_precision(expected,literal,approximate=relation!='=')
                    or math.isclose(expected,float(literal),rel_tol=.005,abs_tol=1e-12)):
                issues.append(f'{description}与按题给观测时刻独立复算的 {expected:.8g} {unit}⁻¹ 冲突。')
                break
    return issues


def marked_chart_conclusion_issues(evidence, conclusion):
    guide = next((item for item in evidence if item.startswith('按题给已核对的线条与交点作答。')),None)
    if guide is None:
        return []
    labels = re.findall(r'([A-Z]) 是零净速率点',guide)
    missing = [label for label in labels if not re.search(r'(?<![A-Za-z])'+label+r'(?![A-Za-z])',conclusion)]
    return ['结论漏掉已核对的零净速率点编号 '+ '、'.join(missing)+'。'] if missing else []


def sealed_batch_basis_issues(evidence, draft):
    reference = next((item for item in evidence if '同一可达且速率非零' in item),None)
    if reference is None:
        return []
    basis = re.search(r'取初始 ([A-Z]) 的摩尔数 N_\1(?:0|₀) 为基准',reference)
    if not basis:
        return []
    species = basis[1]
    label = r'N_?\{?'+species+r'(?:,?\s*0)\}?'
    total = r'初始总(?:摩尔数|摩尔物料|物质的量)'
    raw = normalized_units(draft).replace('$','')
    for claim in re.finditer(total+r'\s*'+label,raw):
        lead = raw[max(0,claim.start()-12):claim.start()]
        if not re.search(species+r'\s*(?:组分\s*)?的\s*$',lead):
            return [f'转化率的分母 N_{species}0 是初始 {species} 的物质的量。按 V(−r_{species})=N_{species}0 dX/dt 换基准。']
    return []


def stated_reaction_issues(question, draft):
    """Check the coefficients when a single stated reaction is echoed explicitly."""
    def sides(match):
        result = []
        for side in match.groups():
            terms = {}
            try:
                for amount,species in re.findall(REACTION_TERM,side):
                    coefficient = Fraction(amount or '1')
                    if not coefficient:
                        return None
                    terms[species] = terms.get(species,0)+coefficient
            except (ValueError,ZeroDivisionError):
                return None
            result.append(terms)
        return result

    def plain_species(text):
        text = unicodedata.normalize('NFKC',text)
        text = re.sub(r'\\(?:mathrm|text)(?:\{\s*([A-Z])\s*\}|\s+([A-Z])(?![A-Za-z]))',
                      lambda match:match[1] or match[2],text)
        return re.sub(r'\\(?:d?frac|tfrac)\s*\{([0-9]+)\}\s*\{([0-9]+)\}',r'\1/\2',text)

    question = plain_species(question)
    stated = list(REACTION_EXPRESSION.finditer(question))
    if len(stated)!=1 or len(REACTION_ARROW.findall(question))!=1:
        return []
    known = sides(stated[0])
    if not known:
        return []
    draft = plain_species(draft)
    for match in REACTION_EXPRESSION.finditer(draft):
        prefix = draft[max(0,match.start()-24):match.start()]
        if re.search(r'(?:反例|误写|误用|错误写法|写错)[^。！？\n]{0,12}$',prefix):
            continue
        reported = sides(match)
        if not reported or any(a.keys()!=b.keys() for a,b in zip(known,reported)):
            continue
        ratios = {b[species]/value for a,b in zip(known,reported) for species,value in a.items()}
        if len(ratios)!=1:
            return [f'草稿的计量比与题给反应式不一致。按 {stated[0][0]} 的系数写消耗量和生成量。']
    return []


def observation_time_issues(question, draft):
    """Check a single measured time when the draft repeats it as a given value."""
    measured = r'(?<![a-z\d.])('+NUMBER+r')\s*'+TIME+r'(?![a-z])\s*(?:时|后)'
    measurement = r'(?:转化率?|出(?:口|料)浓度|测得|实测|观察到|[XC]_\{?[A-Z]\}?\s*=)'
    contextual = measured + r'(?=[^。；;!?\n]{0,17}'+measurement+r')'
    given = re.findall(contextual,normalized_units(question))
    if len(given)!=1 or float(given[0][0])<=0:
        return []
    value,unit = given[0]
    actual = float(value)*TIME_IN_SECONDS[unit]
    if not math.isfinite(actual):
        return []
    text = normalized_units(draft).replace('$','').replace(r'\(','').replace(r'\)','')
    recalled = r'(?:已知|题给|题设)[^。；;!?\n]{0,18}(?<![a-z\d.])(?:t\s*=\s*)?'+contextual
    measured_tuple = (r'(?:观测点|实测点|测量点|(?:给定|题给|实测|测得)(?:的)?数据点)'
                      r'\s*(?:为|取|:)?\s*\(?\s*t\s*=\s*'
                      r'('+NUMBER+r')\s*'+TIME+r'(?![a-z])(?=\s*[,;)])')
    references = [*re.findall(recalled,text), *re.findall(measured_tuple,text,re.I)]
    for literal,display_unit in references:
        if float(literal)<=0 or not matches_precision(actual,literal,TIME_IN_SECONDS[display_unit.lower()]):
            return [f'草稿引用的观测时刻与题给 {value} {unit} 冲突。按该时刻复核代入。']
    return []


INPUT_ASSIGNMENT = re.compile(
    r'(?<![A-Za-z0-9_\\])([A-Za-z][A-Za-z0-9]{0,5})_\{?([A-Za-z0-9,]{1,10})\}?'
    r'\s*(=|为|≈|\\approx)\s*'
)
GIVEN_CONTEXT = re.compile(r'原(?:题|表|始数据)|已知|按题给|题给|题设|题面|给定的|数据表')
CHANGED_CONTEXT = re.compile(r'假设|假定|若把|若取|示例|误写|错把|另一个|另一工况|比对工况|改为|变为|更新为')


def input_units(text):
    text = normalized_units(text).replace('$','')
    return re.sub(r'\\[\[\]()\]{}]','',text)


def dimensioned_assignments(text):
    for label in INPUT_ASSIGNMENT.finditer(text):
        tail = text[label.end():]
        claim = PLAIN_NUMBER.match(tail)
        follows = tail[claim.end():] if claim else ''
        if not claim or not claim[2] or claim[2]=='%' or re.match(r'[^\S\n]*(?:[a-zA-Z^*/+×−-]|\.\d)',follows):
            continue
        literal,units = claim.groups()
        if units=='°C' and label[1]=='T':
            dimensions,scale = unit_basis('K')
            offset = 273.15
        else:
            dimensioned = unit_basis(units)
            if dimensioned is None:
                continue
            dimensions,scale = dimensioned
            offset = 0.0
        quantity = float(literal)*scale+offset
        if math.isfinite(quantity):
            yield label, literal, units, dimensions, scale, offset, quantity


def stated_input_quantity_issues(question, visible_answer):
    """Check an explicit restatement of a uniquely specified dimensional input."""
    given = {}
    ambiguous = set()
    for label,literal,units,dimensions,_,_,quantity in dimensioned_assignments(input_units(question)):
        key = label[1],label[2]
        if key in given and given[key][:2]!=(dimensions,quantity):
            ambiguous.add(key)
        given[key]=(dimensions,quantity,literal,units)
    if not given.keys()-ambiguous:
        return []

    flagged = {}
    for sentence in re.split(r'[。!?！？;\n]',input_units(visible_answer)):
        for label,literal,_,dimensions,scale,offset,quantity in dimensioned_assignments(sentence):
            key = label[1],label[2]
            if key not in given or key in ambiguous or key in flagged:
                continue
            prefix = sentence[:label.start()]
            markers = list(GIVEN_CONTEXT.finditer(prefix))
            if not markers or CHANGED_CONTEXT.search(prefix[markers[-1].end():]):
                continue
            expected_units,expected,value,unit = given[key]
            expected_scalar = (expected-offset)/scale
            exact_zero = label[3]=='=' and float(literal)==0 and expected_scalar!=0 and offset==0
            if (dimensions==expected_units and not exact_zero
                    and (matches_precision(expected_scalar,literal,approximate=label[3]!='=')
                         or math.isclose(quantity,expected,rel_tol=2e-8))):
                continue
            symbol = '_'.join(key)
            flagged[key]=f'草稿复述的 {symbol} 与题给 {value} {unit} 不一致。按原输入与单位复核。'
    return list(flagged.values())


def half_life_fit_issues(evidence, draft):
    """Verify a reported trend-line intercept on explicitly labelled log axes."""
    reference = next((item for item in evidence if '等摩尔路径只能检验' in item),None)
    if reference is None:
        return []
    reference = normalized_units(reference)
    slope = re.search(r'斜率 m=('+NUMBER+r')',reference)
    intercept = re.search(r'截距 b=('+NUMBER+r')',reference)
    if not slope or not intercept:
        return []

    pressure = {'pa':1,'kpa':1000,'mpa':1e6,'bar':1e5,'atm':101325}
    log_pressure = r'P_?\{?0\}?'
    log_time = r't_?\{?1\s*/\s*2\}?'
    answer = normalized_units(draft).replace('$','')
    draft_scales = []
    reference_scales = []
    for symbol,units in ((log_pressure,pressure),(log_time,TIME_IN_SECONDS)):
        choices = '|'.join(sorted(units,key=len,reverse=True))
        axis = (r'(?<![A-Za-z])(?:\\)?ln\s*[\[(]\s*'+symbol+r'\s*/\s*\(?\s*'
                r'(?:1\s*)?('+choices+r')\s*[\])]')
        for content,values in ((reference,reference_scales),(answer,draft_scales)):
            names = {value.lower() for value in re.findall(axis,content,re.I)}
            if len(names)!=1:
                return []
            values.append(units[names.pop()])
    p_ref,t_ref = reference_scales
    p,t = draft_scales
    expected = float(intercept[1])+math.log(t_ref/t)-float(slope[1])*math.log(p_ref/p)
    equation = (r'(?<![A-Za-z_])Y\s*(?:=|≈|\\approx)\s*'+NUMBER
                +r'\s*(?:\*|·)?\s*X\s*([+-])\s*('+NUMBER+r')')
    bounds = [sign+amount.lstrip('+') for sign,amount in re.findall(equation,answer)]
    reported = re.findall(r'(?:截距\s*(?:b\s*)?(?:为|是|=|≈)|(?<![A-Za-z_])b\s*=)\s*('+NUMBER+r')',answer)
    for raw in (*bounds,*reported):
        if not re.fullmatch(NUMBER,raw):
            continue
        if not (matches_precision(expected,raw,approximate=True)
                or math.isclose(expected,float(raw),rel_tol=.005)):
            return [f'趋势线截距与所列对数坐标不合。按这两个参考单位复算为 {expected:.9g}。']
    return []


def pore_volume_equation_issues(evidence, draft):
    """Check dimensional consistency of a stated pore-to-particle volume relation."""
    if not any('按课程的曲折因子定义' in item for item in evidence):
        return []
    volume = r'V_?(?:\{p\}|p)'
    mass = r'(?<![A-Za-z0-9_])m(?:_\{?p\}?)?(?![A-Za-z0-9_]|\s*\^)'
    pore = r'(?<![A-Za-z0-9_])V_?(?:\{pore\}|pore)(?![A-Za-z0-9_])'
    symbols = (
        (r'(?:\\rho|ρ)_?(?:\{p\}|p)(?![A-Za-z0-9_])','(1 g/cm^3)'),
        (r'(?:\\varepsilon|\\epsilon|ε)(?:_\{?p\}?)?(?![A-Za-z0-9_])','1'),
        (mass,'(1 g)'),
    )
    geometric = {'长度':3}
    specific = {'长度':3,'质量':-1}
    for span in MATH_SPAN.finditer(draft):
        pieces = re.split(COMPARISON,normalized_units(span[span.lastindex]))
        if len(pieces)<2 or not re.fullmatch(volume+r'(?:\s*/\s*m(?:_\{?p\}?)?)?',pieces[0].strip()):
            continue
        rhs = pieces[1]
        if not re.search(pore,rhs):
            continue
        for alias,quantity in symbols:
            rhs = re.sub(alias,quantity,rhs)
        admissible = (specific,) if '/' in pieces[0] else (geometric,specific)
        # Authors may use V_pore for a total or a mass-specific volume.
        checked = [quantity_product(re.sub(pore,proxy,rhs)) for proxy in ('(1 cm^3)','(1 cm^3/g)')]
        parsed = [item[0] for item in checked if item is not None]
        if parsed and not any(basis in admissible for basis in parsed):
            return ['孔容与颗粒外形体积的量纲不符。颗粒外形体积=总孔容/孔隙率，或由颗粒质量/表观密度计算。']
    return []


def closed_conversion_issues(evidence, conclusion, draft):
    """Require and check the requested exit conversion for the closed dispersion proof."""
    key = '故 X=1−C_out/C_feed='
    reference = next((item for item in evidence if key in item),None)
    if reference is None:
        return []
    match = re.search(re.escape(key)+'('+NUMBER+r')',reference)
    if match is None:
        return []
    expected = float(match[1])
    label = (r'(?<![A-Za-z\d_])(?:X(?:_\{?[Aa](?:,\s*out)?\}?)?|x_\{?[Aa]\}?|(?:出口)?转化率)'
             r'\s*(?:约为|约|估得|估为|算得|为|等于|是|:|'+COMPARISON+r')\s*([^。!?;\n,]{1,150})')

    def values(text):
        normalized = normalized_units(text).replace('$','').replace(r'\(','').replace(r'\)','')
        for claim in re.finditer(label,normalized):
            trailing = re.split(COMPARISON,claim[1])[-1].strip()
            number = PLAIN_NUMBER.match(trailing)
            if not number or number[2] not in (None,'%'):
                continue
            if re.match(r'\s*(?:[A-Za-z_.+\-^*/×÷]|\\(?:times|cdot))',trailing[number.end():]):
                continue
            yield float(number[1])/(100 if number[2] else 1)

    claims = list(values(conclusion)) or list(values(draft))
    if not claims:
        return [f'答卷缺少出口转化率数值。闭式边界独立复算 X={expected:.8g}，给出所用出口浓度比。']
    if any(not math.isclose(value,expected,rel_tol=.005,abs_tol=1e-6) for value in claims):
        return [f'出口转化率与闭式边界独立复算 X={expected:.8g} 冲突。']
    return []


def computed_conclusion_issues(evidence, conclusion):
    checks = (
        ('本表两种插值不等', (
            ('原速率线性积分 t_r', r'(?<![A-Za-z_])t_\{?(?:r|q|linear_?q)\}?','原速率线性的反应时间','min'),
            ('倒数线性积分 t_inv', r'(?<![A-Za-z_])t_\{?(?:inv|(?:linear_?)?1/q)\}?','倒数线性的反应时间','min'),
        )),
        ('与终速的 Re_t 分开', (
            ('得到 Re_t', r'(?<![A-Za-z_])re_\{?t\}?','终速雷诺数',None),
            ('床膨胀用操作 Re', r'操作\s*re','操作雷诺数',None),
            ('u_t', r'u_\{?t\}?','终端速度','m/s'),
            ('ε_f=(u/u_t)^(1/n)', r'(?:ε|\\epsilon|\\varepsilon)_\{?f\}?','床内孔隙率',None),
            ('得 L_f', r'l_\{?(?:f|c)\}?','浓相高度','m'),
            ('L_2', r'l_?\{?(?:2|d)\}?','稀相高度','m'),
        )),
        ('同一可达且速率非零', (
            ('速率比',r'(?:速率比|恒压与恒容之比)','恒压对恒容转化速率比',None),
        )),
        ('两种孔内扩散阻力相加', (
            ('d₀=4ε/(ρ_pS_g)',r'(?<![A-Za-z_])d_?\{?0\}?','平均孔径','m'),
            ('D_K',r'd_\{?k(?:,\s*[a-z]+)?\}?','Knudsen 扩散系数','cm^2/s'),
            ('D_e=εD/τ',r'd_\{?e\}?','颗粒有效扩散系数','cm^2/s'),
        )),
        ('单位 z 的平推耗时', (
            ('最少总空时 τ_min', r'(?:τ|\\tau)_\{?(?:min|total)\}?', '最小总空时', 's'),
        )),
        ('等摩尔路径只能检验', (
            ('斜率 m', r'(?<![A-Za-z_])m', '趋势线斜率', None),
            ('总级数 n=1−m', r'(?<![A-Za-z_])n', '总级数', None),
        )),
        ('按课程的曲折因子定义', (
            ('k_v=k_mρ_p', r'k_\{?v\}?', '体积基准速率常数', 's^-1'),
            ('D_e=εD_K/τ', r'd_\{?e\}?', '孔内有效扩散系数', 'cm^2/s'),
            ('/φ_R²', r'(?:η|\\eta)', '颗粒有效因子', None),
        )),
        ('以极限温度作 Arrhenius 比', (
            ('D_e=εD_K/τ',r'd_\{?e\}?','孔内有效扩散系数','cm^2/s'),
            ('|ΔH|D_e C_s/λ_e',r'(?:Δ|\\delta)\s*t_\{?(?:max|bound)\}?|(?:冷却量|温升)上界','颗粒温差上界','K'),
            ('/φ_R²',r'(?:η|\\eta)_\{?iso\}?','等温有效因子',None),
            ('k_ext/k_s',r'k_\{?(?:ext|min|max)\}?\s*/\s*k_\{?s\}?','按温差上界计算的速率常数比',None),
        )),
        ('三者和等于总压', (
            ('无约束峰温',r'(?:无约束峰温|t_\{?(?:peak|opt,unconstrained)\}?)','无约束峰温','K'),
            ('固定组成的平衡温度',r'(?:平衡温度|t_\{?eq\}?)','平衡温度','K'),
            ('最优温度 T',r'(?:温区最优温度|受限最优温度|t_\{?(?:bounded|constrained)\}?)','给定温区的最优温度','K'),
        )),
    )
    issues = []
    answer = normalized_units(conclusion).replace('$','').replace('**','')
    answer = answer.replace(r'\_','_')
    answer = re.sub(r'\(\s*(?:无量纲|无单位)\s*\)','',answer)
    product_follows = r'\s*(?:[+*/^×÷(]|[−-]|\\times|\\cdot)'
    for marker, quantities in checks:
        reference = next((entry for entry in evidence if marker in entry), None)
        if not reference:
            continue
        for key, label, name, unit in quantities:
            measured = re.search(re.escape(key) + r'(?:=|\s+)('+NUMBER+r')', reference)
            if not measured:
                continue
            expected = float(measured[1])
            dimensions, basis = unit_basis(unit) if unit else ({},1)
            pattern = label + r'[ \t]*\)?[ \t]*('+COMPARISON+r'|:|为)[ \t]*'
            for declaration in re.finditer(pattern, answer, re.I):
                line_start = answer.rfind('\n',0,declaration.start())+1
                prefix = answer[line_start:declaration.start()].strip()
                if prefix not in ('+','-','*') and prefix.endswith(('+','-','*','/','=','^')):
                    continue
                tail = answer[declaration.end():].partition('\n')[0]
                claim = PLAIN_NUMBER.match(tail)
                if not claim or re.match(product_follows,tail[claim.end():]):
                    continue
                amount, shown_unit = claim.groups()
                if not shown_unit and re.match(r'\s*[A-Za-z_.\d]',tail[claim.end():]):
                    continue
                if shown_unit not in (None,'%'):
                    printed = unit_basis(shown_unit)
                    if printed is None:
                        continue
                else:
                    if unit and not shown_unit:
                        continue
                    printed = ({},.01 if shown_unit else 1)
                if printed[0] != dimensions:
                    issues.append(f'{name}的单位与本机复算基准冲突。')
                    break
                literal = float(amount)
                erroneous_zero = declaration[1]=='=' and literal==0 and expected!=0
                if erroneous_zero or not (matches_precision(expected*basis, amount, printed[1], declaration[1]!='=')
                                            or math.isclose(expected*basis, literal*printed[1], rel_tol=.005)):
                    suffix = (' '+unit) if unit else ''
                    issues.append(f'{name}和本机复算 {expected:.8g}{suffix} 冲突。')
                    break
    return issues


def rate_interpolation_issues(evidence, draft):
    if not any('本表两种插值不等' in item for item in evidence):
        return []
    positive_equality = (
        r'两(?:种|个|者)[^。！？；，\n]{0,36}(?:结果|时间|积分值|数值(?:积分)?)(?:[^。！？；，\n]{0,12})'
        r'(?:相等|等价|相同|一致)'
    )
    answer = normalized_units(draft).replace('**','')
    for claim in re.finditer(positive_equality,answer):
        prefix = re.split(r'[。!?;,\n]',answer[max(0,claim.start()-16):claim.end()])[-1]
        if not re.search(r'不|非|未|只有|仅当|恒定|恒为|单位|量纲|积分形式|显式公式',prefix):
            return ['两种插值的积分冲突。非恒定正耗率段应有原速率线性的时间小于倒数线性的时间。']
    return []


def mixing_basis_issues(evidence, draft):
    reference = next((item for item in evidence if '按新累计基准 X=' in item),None)
    if not reference:
        return []
    expected = float(re.search(r'按新累计基准 X=[^=]+=(' + NUMBER + ')',reference)[1])
    answer = normalized_units(draft).replace('**','').replace('$','')
    label = r'(?:X_\{?(?:mix|new)\}?|(?:累计|混合后|重定义)[^\n:。]{0,20}转化率)'
    for match in re.finditer(label+r'[ \t]*(?::|为|'+COMPARISON+r')[ \t]*([^。\n]+)',answer,re.I):
        tail = re.split(COMPARISON,match[1])[-1].strip()
        claim = PLAIN_NUMBER.match(tail)
        if not claim or claim[2] not in (None,'%') or re.match(r'\s*[a-z\d+×÷^*/(.-]',tail[claim.end():],re.I):
            continue
        value = float(claim[1])/(100 if claim[2] else 1)
        if not math.isclose(value,expected,rel_tol=.005,abs_tol=1e-6):
            return [f'混合转化率和累计 A 进料基准复算 X={expected:.8g} 冲突。']
    return []


def assumption_issues(question, draft, raw=None):
    """Flag specific contradictions between a proof and its stated physical model."""
    issues=observation_time_issues(question,raw if raw is not None else draft)
    normalized=unicodedata.normalize('NFKC',question)
    if '非基元' in normalized and '级数' in normalized:
        slow_order = (r'(?:指数|反应级数)[^。！？\n]{0,20}(?:必须|直接|总是)[^。！？\n]{0,20}'
                      r'(?:慢步|速率决定步骤|控速步骤)[^。！？\n]{0,16}(?:计量数|计量系数)')
        if any(not re.search(r'不(?:能|可|必|能说|是|总是|一定)|未必',m[0])
               for m in re.finditer(slow_order,draft)):
            issues.append('总反应的表观级数来自消去中间体后的速率式。慢步的计量数不能普遍当作总体反应级数。')
    if ('固定床' in normalized and '有效因子' in normalized and '转化率' in normalized
            and re.search(r'沿床.{0,8}恒定|恒定.{0,8}有效因子',normalized)):
        exit_average = (r'(?:使用|采用|取|用)[^。！？\n]{0,16}出口[^。！？\n]{0,38}'
                        r'(?:代表|作为)[^。！？\n]{0,18}(?:全床|床层内|平均本征速率)')
        negated = r'(?:不应|不能|不可|不宜|不必|没有|不|不要)\s*(?:直接|只|仅)?\s*$'
        if any(not re.search(negated,draft[max(0,m.start()-10):m.start()]) for m in re.finditer(exit_average,draft)):
            issues.append('固定床的出口组成只适用出口截面。按局部组成积分，同一位置的实际消耗速率是 η 倍本征消耗速率。')
    if ('吸收' in normalized and '气膜' in normalized and '液膜' in normalized
            and re.search(r'亨利|两膜',normalized)):
        opposite = r'k_?\{?l\}?\s*\(\s*c_?\{?g\}?\s*-\s*c_?\{?s\}?\s*\)'
        bulk = r'c_?\{?g\}?\$?\s*为(?:主体液相|液相主体)浓度'
        interface = r'c_?\{?s\}?\$?\s*为(?:界面液相|液相界面)浓度'
        normal_draft = normalized_units(draft)
        if all(re.search(pattern,normal_draft,re.I) for pattern in (opposite,bulk,interface)):
            issues.append('吸收方向的液膜驱动力是界面浓度减主体液相浓度。若忽略气膜，用气相主体分压和亨利式求界面浓度。')
        mixed_basis = r'K_\{?G\}?\s*\(\s*p_\{?[gG](?:,\s*bulk)?\}?\s*-\s*p_\{?i\}?\s*\)'
        if re.search(mixed_basis,normal_draft):
            issues.append('总传质系数要配两侧主体间的总驱动力 p_G−HC_L。气相主体与界面之间的分压差只配气膜系数。')
    conversion=re.search(r'转化率\s*(?:为|=|达到|取)?\s*('+NUMBER+r')\s*%',normalized)
    if (re.search(r'全混|CSTR',normalized,re.I) and re.search(r'两股|多股|几股',normalized)
            and conversion and 0<float(conversion[1])<=100):
        entrance=r'(?:入口|进料口)\s*(?:与|和|及|、)\s*(?:出口|出料口)'
        equal=(entrance+r'[^。！？\n]{0,16}浓度\s*(?:均|完全|都)?(?:相同|相等|一致|取混合后)'
               +r'|包括\s*'+entrance+r'[^。！？\n]{0,22}浓度\s*(?:都|均)?(?:是)?均匀')
        if re.search(equal,draft):
            issues.append('正转化条件下保留进料浓度与出口浓度的差。两股进料的混合浓度用于入口流率，釜内与出口浓度用于净速率。')
    if ('脉冲' in normalized and '示踪' in normalized and re.search(r'\bA\s*=\s*\\int\b',draft)):
        if re.search(r'(?:\\tau|τ)\s*=\s*(?:A\s*/\s*[A-Za-z]|\\frac\{A\}\{)',draft):
            issues.append('示踪浓度曲线面积用于归一化 E(t)。名义空时按反应器有效容积和流量 τ=V/Q 求，实测均值由 ∫tE(t)dt 求。')
    if ('惰性示踪' in normalized and re.search(r'理想(?:平推流|活塞流|\s*pfr)',normalized,re.I)
            and re.search(r'初始无示踪|初始示踪(?:物|剂)浓度(?:为|=)(?:0|零)',normalized)
            and re.search(r'持续|阶跃',normalized)):
        for sentence in re.split(r'[。！？\n]',draft):
            if (re.search(r'平推|PFR|活塞流',sentence,re.I)
                    and re.search(r'不受时间[^，,]{0,12}影响|与时间无关|从\s*\$?t\s*=\s*0.{0,8}即(?:等于|达到)',sentence)
                    and not re.search(r'稳态|达到后|通过后|[≥>]|\\ge|滞后|延迟|之后|以后|以后的',sentence)):
                issues.append('初始无示踪时，理想平推流出口需延迟一个空时，抵达之前浓度为零，抵达之后才等于入口。')
                break
    if all(word in normalized for word in ('本征','宏观','原粒径')):
        contradiction=(r'必须[^。！？\n]{0,24}(?:排除|消除)[^。！？\n]{0,15}内扩散[^。！？\n]{0,44}原粒径'
                       r'|原粒径[^。！？\n]{0,24}(?:必须|需要)[^。！？\n]{0,14}(?:排除|消除)[^。！？\n]{0,15}内扩散')
        if re.search(contradiction,draft):
            issues.append('原粒径的宏观速率包含该粒径下实际的内扩散影响。分别说明小粒径本征实验与保留原粒径的宏观实验。')
    if ('理想气体' in normalized and '活化能' in normalized and re.search(r'浓度(?:基准|速率式|式)',normalized)
            and re.search(r'分压|p_[A-Za-z]',normalized)):
        energy_as_rate=(r'k_\{?c[\d,]*\}?\s*(?:=|≈|\\approx)\s*'+NUMBER+
                        r'(?:\s*[×·*]\s*10\s*\^?\s*[+-]?\d+)?\s*J\s*\^2\s*/')
        if re.search(energy_as_rate,normalized_units(draft)):
            issues.append('浓度基准速率常数的单位由体积反应速率除以浓度幂次确定。按题给分压单位换算 R_p，活化能可直接用两点速率常数之比求。')
    if ('球形' in normalized and '有效因子' in normalized and re.search(r'Knudsen|克努森',normalized,re.I)
            and re.search(r'有效因子\s*(?:[（(]|\$|\\\()?\s*(?:φ|\\phi)[_\w{}]*\s*(?:=|≈)',draft)):
        issues.append('Thiele 模数 φ 用作自变量。球形颗粒的有效因子 η 要代入球形解求出。')
    return issues
