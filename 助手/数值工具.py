import ast
import math
import operator
import re
import unicodedata


OPERATORS = {
    ast.Add: operator.add, ast.Sub: operator.sub, ast.Mult: operator.mul,
    ast.Div: operator.truediv, ast.Pow: operator.pow,
}
FUNCTIONS = {name: getattr(math, name) for name in ('exp', 'sqrt', 'log10', 'sin', 'cos', 'tan')}
FUNCTIONS.update({'ln': math.log, 'log': math.log, 'abs': abs})
CALCULATION = re.compile(r'\[\[算\s*[：:]\s*([^\]\n]+)\]\]')
NUMBER = r'[+-]?(?:\d+(?:\.\d*)?|\.\d+)(?:e[+-]?\d+)?'
TIME = r'(min|s|h|分钟|秒|小时)'
TIME_IN_SECONDS = {'s': 1, 'min': 60, 'h': 3600, '秒': 1, '分钟': 60, '小时': 3600}
SCIENTIFIC = re.compile(r'('+NUMBER+r')\s*[×*·]\s*10(?:\s*\^\s*([+\-−]?\d+)|([⁺⁻⁰¹²³⁴⁵⁶⁷⁸⁹]+))')


def normalize_numeric_text(text):
    def exponent(match):
        power = unicodedata.normalize('NFKC', match[2] or match[3]).replace('−','-')
        return match[1]+'e'+power
    return unicodedata.normalize('NFKC', SCIENTIFIC.sub(exponent,text)).lower().replace('−','-')


def calculate(expression):
    expression = unicodedata.normalize('NFKC', expression).strip()
    expression = expression.translate(str.maketrans({'×': '*', '÷': '/', '−': '-', 'π': 'p'}))
    expression = expression.replace('^', '**')
    if len(expression) > 240:
        raise ValueError('算式过长')
    try:
        root = ast.parse(expression, mode='eval').body
    except SyntaxError as error:
        raise ValueError('算式格式有误') from error

    def evaluate(node):
        if isinstance(node, ast.Constant) and type(node.value) in (int, float):
            return float(node.value)
        if isinstance(node, ast.Name) and node.id in ('e', 'pi', 'p'):
            return math.e if node.id == 'e' else math.pi
        if isinstance(node, ast.UnaryOp) and type(node.op) in (ast.UAdd, ast.USub):
            value = evaluate(node.operand)
            return value if isinstance(node.op, ast.UAdd) else -value
        if isinstance(node, ast.BinOp) and type(node.op) in OPERATORS:
            right = evaluate(node.right)
            if isinstance(node.op, ast.Pow) and abs(right) > 1000:
                raise ValueError('指数超出范围')
            value = OPERATORS[type(node.op)](evaluate(node.left), right)
            if isinstance(value, (float, int)) and math.isfinite(value):
                return value
            raise ValueError('结果超出实数范围')
        if (isinstance(node, ast.Call) and isinstance(node.func, ast.Name)
                and node.func.id in FUNCTIONS and len(node.args) == 1 and not node.keywords):
            return FUNCTIONS[node.func.id](evaluate(node.args[0]))
        raise ValueError('只支持数字、括号、四则运算、幂和常用函数')

    value = evaluate(root)
    if not math.isfinite(value):
        raise ValueError('结果超出范围')
    return value


def render_calculation(line):
    def solve(match):
        try:
            return f'{calculate(match[1]):.9g}'
        except (ValueError, ArithmeticError):
            return f'〔未能求值：{match[1]}〕'
    return CALCULATION.sub(solve, line)


def parse_columns(text):
    columns = unicodedata.normalize('NFKC', text).split('|')
    if len(columns) != 2:
        raise ValueError('请用 | 分隔两列，列内用逗号分隔')
    values = [[calculate(item) for item in re.split(r'[,，、\s]+', column.strip()) if item]
              for column in columns]
    if len(values[0]) < 2 or len(values[0]) != len(values[1]):
        raise ValueError('两列至少各有两个数，并且行数相同')
    return values


def line_fit(x, y, through_origin=False):
    if len(x) != len(y) or len(x) < 2:
        raise ValueError('两列至少各有两个数，并且行数相同')
    x_center, y_center = (0, 0) if through_origin else (math.fsum(x)/len(x), math.fsum(y)/len(y))
    xx = math.fsum((value-x_center)**2 for value in x)
    if xx == 0:
        raise ValueError('横轴无可用于拟合的变化')
    xy = math.fsum((a-x_center)*(b-y_center) for a, b in zip(x, y))
    m = xy / xx
    b = y_center - m*x_center
    total = math.fsum((v-y_center)**2 for v in y)
    residual = math.fsum((yi-(m*xi+b))**2 for xi, yi in zip(x, y))
    return m, b, 1-residual/total if total else None


def trapezoid(x, y):
    if len(x) != len(y) or len(x) < 2:
        raise ValueError('两列至少各有两个数，并且行数相同')
    if any(b <= a for a, b in zip(x, x[1:])):
        raise ValueError('积分横轴须按严格递增顺序录入')
    return math.fsum((b-a)*(f1+f2)/2 for a, b, f1, f2 in zip(x, x[1:], y, y[1:]))


def regression_report(text):
    first, _, values = text.strip().partition(' ')
    arrhenius = first.lower() in ('arrhenius', '阿伦尼乌斯')
    origin = first == '过原点'
    x, y = parse_columns(values if arrhenius or origin else text)
    if arrhenius:
        if any(value <= 0 for value in [*x, *y]):
            raise ValueError('Arrhenius 拟合需要正的绝对温度 T (K) 与正的 k')
        x, y = [1/T for T in x], [math.log(k) for k in y]
    m, b, r2 = line_fit(x, y, origin)
    metric = 'R²（未中心化）' if origin else 'R²'
    output = [f'y = {m:.10g} x {b:+.10g}', f'斜率 m = {m:.10g}，截距 b = {b:.10g}']
    output.append(f'{metric} = {r2:.10g}' if r2 is not None else '纵轴无变化，R² 不定义。')
    if arrhenius:
        output.append(f'x=1/T (K⁻¹)，y=ln k；E_a=−mR={-m*8.314/1000:.10g} kJ/mol，k₀=exp(b)={math.exp(b):.10g}（与输入 k 同单位）。')
    return '\n'.join(output)


def exact_answer(question):
    """Calculate only single-purpose questions with explicit model, data and units."""
    q = unicodedata.normalize('NFKC', question).lower().replace('−', '-')
    q = re.sub(r'无(?:循环|回流)', '', q)
    if re.search(r'绝热|非等温|非恒|变容|变密度|变体积|压降|循环|回流|串联|连串|并联|平行|分两|二级|级数未知|估算|拟合|灵敏度|验证|改为|改成|或可逆|初始产物|若改|并求|另求|同时求|再求|分别|比较', q):
        return None
    k = re.search(r'(?<![a-z0-9_])k\s*=\s*(' + NUMBER + r')\s*(?:' + TIME + r'\s*\^?\s*\(?-1\)?|/\s*' + TIME + ')', q)
    if k and '不可逆' in q and '一级' in q:
        constant = float(k[1])
        unit_k = k[2] or k[3]
        rest = q[:k.start()] + q[k.end():]
        if not math.isfinite(constant) or constant < 0:
            return None
        if all(term in q for term in ('恒容', '间歇', '恒温')) and re.search(r'求\s*(?:a\s*的)?转化率', q):
            t = re.search(r'(?<![a-z0-9_])t\s*=\s*(' + NUMBER + r')\s*' + TIME, rest)
            if t and 0 <= float(t[1]) < math.inf and not re.search(NUMBER, rest[:t.start()] + rest[t.end():]):
                time = float(t[1]) * TIME_IN_SECONDS[t[2]] / TIME_IN_SECONDS[unit_k]
                result = -math.expm1(-constant*time)
                return (f'X_A = {result:.9g}（{result:.7%}）。\n'
                        f'恒温恒容一级间歇，X_A=1−exp(−kt)=1−exp(−{constant:g}×{time:g})。\n'
                        '[V3.1-06] 反应工程3.1.pdf PDF 第 5–6 页')
        if ('全混釜' in q or 'cstr' in q) and all(term in q for term in ('等温', '恒密度', '稳态')) and re.search(r'求[^。？！]*[体容]积', q):
            volume_flow = re.search(r'(?<![a-z0-9_])q(?:_?0)?\s*=\s*(' + NUMBER + r')\s*(l|m3|m\^3)\s*/\s*' + TIME, rest)
            conversion = re.search(r'(?:转化率\s*[:=]?|\bx(?:_?a)?\s*=)\s*(' + NUMBER + r')\s*(%?)', rest)
            if volume_flow and conversion:
                spans = sorted((volume_flow.span(1), conversion.span(1)))
                other = rest[:spans[0][0]] + rest[spans[0][1]:spans[1][0]] + rest[spans[1][1]:]
                other = re.sub(r'\bm\^?3\b', 'm³', other)
                if re.search(NUMBER, other.replace('³', '')):
                    return None
                x = float(conversion[1]) / (100 if conversion[2] else 1)
                if not (0 <= x < 1 and constant > 0 and 0 < float(volume_flow[1]) < math.inf):
                    return None
                flow = float(volume_flow[1]) * TIME_IN_SECONDS[unit_k] / TIME_IN_SECONDS[volume_flow[3]]
                unit_q = 'L' if volume_flow[2] == 'l' else 'm³'
                result = flow*x/(constant*(1-x))
                asked_unit = re.search(r'求[^。？！]*[体容]积\s*\((l|m3|m\^3)\)', q)
                output_unit = unit_q
                if asked_unit:
                    output_unit = 'L' if asked_unit[1] == 'l' else 'm³'
                    if output_unit != unit_q:
                        result = result*1000 if output_unit == 'L' else result/1000
                return (f'V = {result:.9g} {output_unit}。\n'
                        f'取全混釜出口速率，V=Q₀X/[k(1−X)]={flow:g}×{x:g}/[{constant:g}×(1−{x:g})]，代入的体积单位为 {unit_q}。\n'
                        '[V3.1-22] 反应工程3.1.pdf PDF 第 20–23 页')
    slope_pattern = r'斜率(?:为|是|\s|[:=])*(' + NUMBER + r')\s*k\b'
    slope = re.search(slope_pattern, q)
    if (slope and ('arrhenius' in q or '阿伦尼乌斯' in q) and '活化能' in q
            and re.search(r'ln\s*\(?\s*k', q) and re.search(r'(?<!\d)1\s*/\s*t\b', q)
            and re.search(r'(?:是多少|多少|求(?:出)?活化能)', q)
            and not re.search(r'1000\s*/\s*t|℃|°c|气体常数|log10|指前因子|活化能和', q)):
        m = float(slope[1])
        if not math.isfinite(m):
            return None
        return (f'E_a = {-m*8.314/1000:.9g} kJ/mol。\n'
                f'Arrhenius 斜率 m=−E_a/R，E_a=−({m:g})×8.314 J/mol，再除以 1000。\n'
                '[M11] 一元线性趋势线与 Arrhenius 换算')
    return None
