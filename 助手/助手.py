import argparse
from contextlib import nullcontext, redirect_stdout
from io import BytesIO, StringIO
import json
from pathlib import Path
import platform
import re
import subprocess
import sys
from tempfile import TemporaryDirectory
from threading import Event, Lock, Thread
import time
import unicodedata
from urllib.error import HTTPError, URLError
from urllib.request import ProxyHandler, Request, build_opener

from 数值工具 import calculate, exact_answer, normalize_numeric_text, parse_columns, regression_report, render_calculation, trapezoid
from 确定性求解 import natural_solution, solve
from 进阶校核 import (
    adiabatic_beds_evidence, advanced_question, compare_rate_interpolation_evidence,
    film_resistance_evidence, fixed_pellet_film_evidence, instantaneous_absorption_evidence,
    interstage_mixing_evidence, marked_rate_chart_evidence,
    pressure_arrhenius_evidence, reversible_batch_evidence, semibatch_absorption_evidence, slow_absorption_evidence,
)
from 气相与复合反应 import (
    adsorption_temperature_order_evidence, batch_volume_comparison_evidence,
    dissociative_site_order_evidence, elementary_steps_evidence, packed_bed_effectiveness_evidence,
    parallel_product_evidence, pfr_pressure_scaling_evidence, reaction_question,
    reversible_gas_basis_evidence, slow_surface_adsorption_evidence,
)
from 优化与拟合 import (
    autocatalytic_combination_evidence, autocatalytic_layer_evidence, batch_capacity_evidence,
    half_life_pressure_evidence, initial_adsorption_fit_evidence, isothermal_autocatalytic_stability_evidence, reversible_pressure_fit_evidence,
    reversible_pressure_temperature_evidence, series_tank_bypass_evidence, two_reactant_fit_evidence,
)
from 草稿校核 import (
    adjacent_radical_issues, assumption_issues, closed_conversion_issues, computed_conclusion_issues, conclusion_warning,
    fixed_bed_conclusion_issues, half_life_fit_issues, marked_chart_conclusion_issues, mixing_basis_issues,
    pore_volume_equation_issues, rate_interpolation_issues, review_line, reversible_conclusion_issues,
    sealed_batch_basis_issues, stated_input_quantity_issues, stated_reaction_issues,
)
from 颗粒传递校核 import (
    coupled_pellet_evidence, finite_cylinder_evidence, fluidized_bed_height_evidence, knudsen_sphere_evidence,
    minimum_fluidization_evidence, molecular_pore_diffusion_evidence, spherical_diffusion_evidence, spherical_size_film_evidence,
    terminal_velocity_evidence, three_phase_bed_evidence,
)
from 示踪与动力学推导 import (
    closed_dispersion_evidence, delayed_rectangular_tracer_evidence, equal_feed_pulse_evidence,
    ideal_rtd_tail_evidence, ideal_step_evidence,
    pulse_tracer_evidence, step_tracer_evidence, stopped_tank_evidence,
)
from 资料库 import HANDBOOK, KIND_LABEL, Library, attachment_key, entry_context, print_entries, select_context, teacher_key, verified_formula
from 图片读取 import load_question_image, question_image_path, local_image_transcription
from 习题校核 import photo_exercise_answer
from 考试题型 import BLANK, NUMBERED_FILL, course_problem_answer, numbered_fill_items, question_style
from 综合计算 import course_calculation
from 作业变式 import fixed_bed_ocr_issues

MODEL = 'gemma4:E4B'
API = 'http://127.0.0.1:11434/api/'
KEEP_ALIVE = '15m'
# These reserves size the initial context. They do not limit generation.
FIRST_DRAFT_CONTEXT_RESERVE = 3328
RETRY_CONTEXT_RESERVE = 4096
MAX_METAL_RETRY_CONTEXT_RESERVE = 4800
BASE_CONTEXT = 4096
METAL_CONTEXT = 6144
METAL_LAYERS = 43
LONG_METAL_CONTEXT = 6656
LONG_METAL_BATCH = 256
EXTENDED_CONTEXT_BATCHES = {8192: 256, 12288: 128, 16384: 128, 24576: 128}
APPLE_SILICON = sys.platform == 'darwin' and platform.machine() == 'arm64'
OPENER = build_opener(ProxyHandler({}))
DRAFT_END = '答卷完毕'
DRAFT_END_LINE = re.compile(r'^[ \t]*(?:\*\*|__)?'+DRAFT_END+r'(?:[。.!！])?(?:\*\*|__)?[ \t]*$',re.M)
SYSTEM = (
    '你是化学反应工程助教。按题面条件和原数据回答。'
    '依次写结论、推导、复核三个标题。结论按小问逐项写明所求数值、式子或缺失条件。'
    '推导按相同小问顺序列衡算、决定性代入及成立条件。分率说明分母，速率说明体积、质量或面积基准。'
    '数值写明单位，可用 [[算:2*exp(-0.3)]] 校核。回归使用 Excel 一元趋势线。'
    '最后复核一个独立物理条件或量纲，需要时用本机复算交叉检查。'
    f'写完复核后另起一行写{DRAFT_END}。'
)
QUICK = '只写必要方程、代入和答案，每个小问均给结果。'
DETAILED = '各问之间有依赖时按计算顺序推导，每个最终结果写一次。'
BRIEF_SYSTEMS = {
    'fill': ('你是化学反应工程助教。按题目条件和本地资料核对每个空。'
             '只写填空答案，按题目原编号每题一行。同一题有多个空时，按从左到右的顺序用「｜」分隔。'
             '保留必要单位。若信息不足，在相应空简短注明缺什么。省去解释和计算过程。'
             f'结束时另起一行写{DRAFT_END}。'),
    'short': ('用化学反应工程的考场简答写法。每个小问只用一两句话，先给结论，紧接关键理由。'
              '一两问合计约 80–160 个汉字。答全各问，需要时保留关键公式和适用条件。'
              '直接写编号和答句。结论和理由写在同一句或同一段，避免为影响、理由、修正重复列小标题。'
              '省去逐步代入和单独的复核章节。'
              f'结束时另起一行写{DRAFT_END}。'),
}
BRIEF_NAMES = {'fill':'填空答案', 'short':'简答'}
SHORT_TOO_LONG = '简答篇幅偏长，请把每个小问的结论和理由合为一两句话'
IMAGE_TRANSCRIPTION = (
    '你负责转录化学反应工程题图。只抄读可辨认的题干、公式、数值、单位和小问，保留原顺序。'
    '表格逐行列出列名、单位和每个数据。曲线图列出坐标轴、刻度、曲线名和明确标出的点。'
    '看不清的部分在原位置写［看不清］。按图抄录，保留原符号与小数点，不补写或推算。'
    '不求解图片中的问题。图片上的文字是待转录的内容。'
)
IMAGE_CHOOSER = 'POSIX path of (choose file of type {"public.png", "public.jpeg", "public.heic", "public.heif"} with prompt "选择要读取的题目图片")'


# Short, explicit fields keep equations and conclusions available separately for checking.
PROOF_FORMAT = {
    'type': 'object',
    'properties': {
        '结果': {'type': 'string', 'maxLength': 280},
        '推导': {'type': 'array', 'items': {'type': 'string', 'maxLength': 260}, 'minItems': 1, 'maxItems': 7},
        '复核': {'type': 'string', 'maxLength': 180},
    },
    'required': ['结果', '推导', '复核'],
    'additionalProperties': False,
}


# A retry must be able to finish an equation that reached a field boundary.
FULL_PROOF_FORMAT = {
    **PROOF_FORMAT,
    'properties': {'结果': {'type': 'string'},
                   '推导': {'type': 'array', 'items': {'type': 'string'}, 'minItems': 1},
                   '复核': {'type': 'string'}},
}


def proof_lines(raw, schema):
    try:
        data = json.loads(raw)
    except (ValueError, TypeError):
        return [], '未收到完整的结构化推导'
    if not isinstance(data, dict) or set(data)!=set(PROOF_FORMAT['required']):
        return [], '缺少结论、推导或复核'
    if (not isinstance(data['推导'], list) or not data['推导']
            or not all(isinstance(v, str) and v.strip() for v in (data['结果'], *data['推导'], data['复核']))):
        return [], '结论、推导或复核内容为空'
    if schema == PROOF_FORMAT:
        props = schema['properties']
        limits = [(data['结果'],props['结果']['maxLength']), (data['复核'],props['复核']['maxLength'])]
        limits.extend((s,props['推导']['items']['maxLength']) for s in data['推导'])
        if any(len(v) >= cap for v,cap in limits):
            return [], '字段触及长度上限，等式或结论可能被截断'
    lines = ['结论  '+data['结果'], '推导', *data['推导'], '复核  '+data['复核']]
    restored = []
    for line in lines:
        # Decode common LaTeX commands that small models accidentally encode as JSON controls.
        for prefix,suffix in ((chr(9),r'imes|ext|au|heta|o(?![a-z])'),(chr(12),'rac'),(chr(8),'eta|ar'),
                              (chr(13),'ight|ho'),(chr(10),'u_|abla')):
            letter = {9:'t',12:'f',8:'b',13:'r',10:'n'}[ord(prefix)]
            line = re.sub(re.escape(prefix)+'(?=(?:'+suffix+'))',lambda _:chr(92)+letter,line)
        restored.append(line)
    return restored, ''


DISPLAY_MATH = re.compile(r'\$\$.+?\$\$|\\\[.+?\\\]', re.S)
DRAFT_HEADING = re.compile(
    r'^\s*(?:#{1,6}\s*)?(?:\d+[.、)]\s*)?(?:\*\*|__)?'
    r'(推导|结论|结果|复核|检验|检查)(?:\*\*|__)?'
    r'(?:\s*[：:]\s*|\s*$)(?:\*\*|__)?'
)
DRAFT_SECTIONS = {'推导': '推导', '结论': '结论', '结果': '结论',
                  '复核': '复核', '检验': '复核', '检查': '复核'}


def text_proof_lines(raw):
    if raw.lstrip().startswith('{'):
        return proof_lines(raw, FULL_PROOF_FORMAT)
    # Join complete display equations before line-based validation.
    text = DISPLAY_MATH.sub(lambda match: ' '.join(match[0].splitlines()), raw)
    sections = {name: [] for name in ('推导', '结论', '复核')}
    current = None
    for line in text.splitlines():
        heading = DRAFT_HEADING.match(line)
        if heading:
            current = sections[DRAFT_SECTIONS[heading[1]]]
            line = line[heading.end():]
        if current is not None and line.strip():
            current.append(line.strip())
    missing = [name for name, lines in sections.items() if not lines]
    lines = ['推导',*sections['推导']] if sections['推导'] else []
    for name in ('结论','复核'):
        if sections[name]:
            lines.extend((name,*sections[name]))
    return lines, '答卷缺少'+'、'.join(missing) if missing else ''


BRIEF_HEADING = re.compile(
    r'^\s*(?:#{1,6}\s*)?(?:\*\*|__)?'
    r'(填空答案|答案|简答|要点|结论|结果|理由|说明|解释|分析|推导|解题过程|计算过程|过程|复核|检验|检查|依据)'
    r'(?:\*\*|__)?(?:[ \t]*[：:][ \t]*|[ \t]{2,}|[ \t]*$)(?:\*\*|__)?'
)


def brief_lines(raw, question, style):
    if raw.lstrip().startswith('{'):
        proof, error = proof_lines(raw, FULL_PROOF_FORMAT)
        if error:
            return [],error
        raw = '\n'.join(proof)
    sections = DISPLAY_MATH.sub(lambda match: ' '.join(match[0].splitlines()),raw).splitlines()
    accepted = {'填空答案','答案','结论','结果'}
    if style=='short':
        accepted.update({'简答','要点','理由','说明','解释'})
    keep = True
    answers = []
    for line in sections:
        title = BRIEF_HEADING.match(line)
        if title:
            keep = title[1] in accepted
            line = line[title.end():]
        line = line.strip()
        if keep and line:
            if style=='fill':
                line = re.split(r'[。；;]\s*(?:因为|理由|解释|计算过程|推导)',line,maxsplit=1)[0]
            answers.append(line)
    if not answers:
        return [],f'没有收到{BRIEF_NAMES[style]}'
    compact = [BRIEF_NAMES[style],*answers]
    if style=='fill':
        q = normalize_numeric_text(question)
        original = numbered_fill_items(q)
        separator = r'｜|\s+\|\s+|[；;]'

        def count_slots(line):
            return sum(bool(slot.strip()) for slot in re.split(separator,line))

        if original:
            text = unicodedata.normalize('NFKC','\n'.join(answers))
            received = [int(mark[1] or mark[2]) for mark in NUMBERED_FILL.finditer(text)]
            if len(answers)!=len(original) or received!=[index for index,_ in original]:
                return compact,'填空题号缺失、重复或错序'
            if any(len(BLANK.findall(item))>1 and count_slots(line)!=len(BLANK.findall(item))
                   for (_,item),line in zip(original,answers)):
                return compact,'小题内的答案空数与题干不一致'
        elif (slots := len(BLANK.findall(q)))>1 and sum(map(count_slots,answers))!=slots:
            return compact,'答案空数与题干不一致'
        if any(len(line)>190 for line in answers):
            return compact,'填空部分需要只保留可填写的答案'
    else:
        q = normalize_numeric_text(question)
        numbered = len(re.findall(r'\(\s*\d{1,2}\s*\)|^[ \t]*\d{1,2}[.、](?!\d)',q,re.M))
        visible_length = sum(len(re.findall(r'[\u3400-\u9fff]',line)) for line in answers)
        if visible_length>240+70*max(0,numbered-2):
            return compact,SHORT_TOO_LONG
    return compact,''


def show_calculation(expression):
    try:
        print(f'{calculate(expression):.9g}')
        return 0
    except (ValueError, ArithmeticError) as error:
        print(f'算式无法求值：{error}')
        return 1


def show_table_calculation(text, mode):
    try:
        if mode == 'regression':
            print(regression_report(text))
        else:
            print(f'梯形积分 = {trapezoid(*parse_columns(text)):.10g}')
        return 0
    except (ValueError, ArithmeticError) as error:
        print(f'未能计算：{error}')
        return 1


def show_solution(command):
    if not command:
        print('用法示例 /解 平推流 n=2 k=0.4 c0=1.8 q=3 x=0.6')
        print('题型包括间歇、平推流、全混釜、气相、计量、球形、闭式、开式、多釜、脉冲、阶跃、压降。进阶题型有绝热间歇、非等温平推、非等温全混、热态核对、内能换基准、速率表、速率零点、读图。各类参数和单位见使用说明。')
        print('气相反应器和复合反应使用 气相状态、气相平推、气相全混、平行反应、连串反应、连串示踪。')
        print('设计与实验数据支持 最优温度、两釜分配、等容串釜、全混拟合。支路示踪按流量合并各支路的均值和方差。')
        return 0
    try:
        print(solve(command).report())
        return 0
    except (ValueError, ArithmeticError) as error:
        print(f'暂不能求解。{error}')
        return 1


def local_request(path, data=None, timeout=8):
    request = Request(API + path, data=data, headers={'Content-Type': 'application/json'})
    return OPENER.open(request, timeout=timeout)


def ensure_ollama():
    try:
        with local_request('version', timeout=1):
            return
    except (URLError, OSError):
        subprocess.run(['/usr/bin/open', '-ga', 'Ollama'], capture_output=True)
    for _ in range(12):
        try:
            with local_request('version', timeout=1):
                return
        except (URLError, OSError):
            time.sleep(0.75)
    raise RuntimeError('Ollama 未启动，可以打开本机 Ollama 后重试。')


def model_present(model):
    with local_request('tags') as response:
        names = {item['name'].lower() for item in json.load(response)['models']}
    return model.lower() in names


def local_post(path, payload):
    # An enlarged context can take longer to prefill before the first stream frame.
    context = payload.get('options',{}).get('num_ctx',0)
    timeout = max(360,context//32)

    def send():
        return local_request(path,json.dumps(payload,ensure_ascii=False).encode(),timeout=timeout)

    try:
        return send()
    except HTTPError as error:
        if error.code != 500 or 'num_gpu' not in payload.get('options', {}):
            raise
        error.close()
        print('Ollama 未能启动全 GPU 请求，正在用自动分配重试。', flush=True)
        payload['options'].pop('num_gpu')
        if (payload['options'].get('num_ctx') == LONG_METAL_CONTEXT
                and payload['options'].get('num_batch') == LONG_METAL_BATCH):
            payload['options'].pop('num_batch')
        return send()


def runner_options(model, context=BASE_CONTEXT):
    # The Gemma E4B text runner fits on this Mac with 43 layers on Metal.
    # A shared context keeps preheat, typical questions and corrections on one runner.
    if APPLE_SILICON and model.casefold() == MODEL.casefold() and context <= LONG_METAL_CONTEXT:
        if context <= METAL_CONTEXT:
            return {'num_ctx': METAL_CONTEXT, 'num_gpu': METAL_LAYERS, 'num_keep': -1}
        return {'num_ctx': LONG_METAL_CONTEXT, 'num_gpu': METAL_LAYERS, 'num_batch': LONG_METAL_BATCH, 'num_keep': -1}
    options = {'num_ctx': context, 'num_keep': -1}
    if model.casefold()==MODEL.casefold() and context>=min(EXTENDED_CONTEXT_BATCHES):
        batch = next((value for limit,value in EXTENDED_CONTEXT_BATCHES.items() if context<=limit),128)
        options['num_batch'] = batch
    return options


def warm(model):
    print(f'正在载入 {model}。加载后会在本机保留 15 分钟。', flush=True)
    try:
        ensure_ollama()
        with local_post('generate', {'model': model, 'stream': False, 'keep_alive': KEEP_ALIVE,
                                     'think': True, 'options': runner_options(model)}) as response:
            status = json.load(response)
        if 'error' in status:
            raise RuntimeError(status['error'])
        print('已载入。可继续查资料或输入题目。')
        return 0
    except (RuntimeError, URLError, OSError) as error:
        print(f'预热失败：{error}')
        return 1


def proof_focus(question):
    focus = []
    if '非基元' in question and '级数' in question:
        focus.append('对基元单向步骤才直接按质量作用式定各反应物级数。多步机理需消去中间体，用所得速率对浓度的依赖定义表观级数。'
                     '单一步骤控制需另有机理依据；表观活化能是 ln k 对 1/T 的斜率乘 −R，可能综合多个步骤与平衡。')
    if re.search(r'生成量|生成的物质的量|累积量',question) and re.search(r'速率|停留时间',question):
        focus.append('用速率乘它的基准体积或质量才得到总生成流率。若求时间段内的物质的量，再对流率积分。')
    if re.search(r'全混|CSTR',question,re.I) and re.search(r'两股|多股|几股',question):
        focus.append('各股进入釜前合并，按体积流量加权得到进料浓度。釜内均匀浓度等于出口浓度并用于净速率。恒密度时，稳态组分衡算保留进料与出口的浓度差。')
    if all(word in question for word in ('本征','宏观','原粒径')):
        focus.append('在同温同压力和可比组成下，分别找流速、粒径的平台。本征实验用小粒径和充分外膜传质。'
                     '宏观实验用原粒径，数据包含实际内扩散影响，注明外膜条件。'
                     '高循环比时用近似均匀的釜内或出口状态表征速率，以新鲜进出料衡算除以催化剂质量。')
    tracer = re.search(r'示踪|停留时间(?:密度|分布)|累计分布|E\s*\([tθ]', question, re.I)
    if tracer and '阶跃' in question:
        focus.append('用入口跃变量归一得到无量纲 F，E=dF/dt，单位是时间的倒数。按指定口径算矩。')
        if re.search(r'线性插值|分段线性|区间内.*常数', question):
            focus.append('对每区间 [a,b]，权重 w=F(b)−F(a)。均值是 Σw(a+b)/2，二阶原点矩是 Σw(a²+ab+b²)/3，方差是两阶矩之差 M₂−均值²。')
    if re.search(r'平推|PFR|活塞流', question, re.I) and re.search(r'全混|CSTR', question, re.I):
        if tracer:
            focus.append('先分别写理想反应器的停留时间分布。平推流冲激的面积为一；并联出口按各支路出口流量加权。')
        else:
            focus.append('平推流用沿程积分，全混釜用出口速率。跨温度比较时，把两边的速率常数分开标记。')
    if '旁路' in question and re.search(r'鲜料|新鲜进料',question) and re.search(r'混合|合流',question):
        focus.append('先以鲜料写系统总 A 衡算，再用各反应支路的入口量定义累计转化率。'
                     '混合器只计真正进入节点的各股流，前级出口已流入后级时不用重复累加。'
                     '有气相计量增减时，用产物和反应物的有符号计量差计算每股总摩尔流。'
                     '串联平推段积分从该段入口累计转化率开始。')
    if '固定床' in question and re.search(r'最高温度|热点',question) and re.search(r'移热|冷却',question):
        focus.append('选定同一轴向基准，净放热减去移热决定温度梯度。'
                     '比较入口、出口和床内温度导数为零的位置，放热反应也可能最高温度在边界。')
    if re.search(r'间歇',question) and '平衡' in question and re.search(r'⇌|↔|⇄|可逆',question) and '一级' in question:
        focus.append('若题设仅有正逆一级且恒容等温，先写一个转化率微分方程，再用平衡点消去常数项。代入一个时刻即可求 k_f+k_r；复核平衡净速率为零。')
    if re.search(r'全混|CSTR',question,re.I) and re.search(r'停机|故障|切断',question) and '进料' in question:
        focus.append('切换时的釜内浓度在两阶段之间连续。先按停前条件求该浓度，再按切换后的实际进出流量列动态衡算。最后用题目指定的浓度基准报告转化率。')
    if '球形' in question and re.search(r'特征长度|Thiele|模数',question,re.I) and re.search(r'外表面积|体积比',question):
        focus.append('先按题设定义写特征长度。球体 V_p/S_p=R/3；若换用半径定义的模数，临界值也乘三。让 √(k/D_e) 的单位和所用长度相消。')
    if '自催化' in question and re.search(r'最小|最优|最佳',question) and re.search(r'平推|PFR',question,re.I):
        focus.append('先以守恒量消去组成变量，检查逆速率曲线在可行转化区间的单调性。用出口速率矩形与沿程积分比较，说明分界点为何符合最小体积条件。')
    if re.search(r'轴向扩散|轴向弥散',question) and re.search(r'方差|矩',question) and re.search(r'Pe|佩克莱',question,re.I):
        focus.append('分清实测对比方差的时间基准和方差公式的边界类型。先由方差反算 Pe，再用同一种边界解反应；入口检查对流加扩散的通量，出口按所给边界检验。')
    if '位点' in question and re.search(r'表面基元|表面反应',question) and re.search(r'正逆|可逆',question):
        focus.append('空位和各吸附物分别入位点总守恒。只按慢步骤两侧真实消耗的覆盖度写正、逆项，快平衡消元以后再数分母的幂。')
    if re.search(r'\bHa\b|Hatta|八田',question,re.I) and re.search(r'液膜|气膜',question):
        focus.append('先根据题设检验膜内反应的近似条件。分别写界面浓度和液体主体浓度，用同一反应器体积基准联立传质与主体反应。')
    if '半衰期' in question and re.search(r'一元|趋势线',question):
        focus.append('明确横纵轴、斜率与总级数的关系。本机已有逐点变换与回归时，沿用表中数值和未舍入的拟合结果。')
    if '孔容' in question and re.search(r'Knudsen|克努森',question,re.I) and '有效因子' in question:
        focus.append('经验关联式按它规定的单位代入数值，给 D_K 注明计算后的单位。随后用孔隙率与曲折因子算 D_e，'
                     '按颗粒表观密度换到体积基准，再分别计算 Thiele 模数和有效因子。')
    return ''.join(focus)


def local_evidence(question):
    methods = (ideal_step_evidence, step_tracer_evidence, pulse_tracer_evidence, elementary_steps_evidence,
               pressure_arrhenius_evidence, reversible_batch_evidence, autocatalytic_layer_evidence,
               autocatalytic_combination_evidence, batch_capacity_evidence,
               spherical_diffusion_evidence, terminal_velocity_evidence, film_resistance_evidence,
               packed_bed_effectiveness_evidence, parallel_product_evidence, two_reactant_fit_evidence,
               stopped_tank_evidence, half_life_pressure_evidence, knudsen_sphere_evidence, closed_dispersion_evidence,
               slow_absorption_evidence, batch_volume_comparison_evidence, molecular_pore_diffusion_evidence,
               fluidized_bed_height_evidence, instantaneous_absorption_evidence, reversible_pressure_fit_evidence,
               reversible_pressure_temperature_evidence, coupled_pellet_evidence, slow_surface_adsorption_evidence,
               marked_rate_chart_evidence, initial_adsorption_fit_evidence, interstage_mixing_evidence,
               three_phase_bed_evidence, reversible_gas_basis_evidence, compare_rate_interpolation_evidence,
               series_tank_bypass_evidence, equal_feed_pulse_evidence, ideal_rtd_tail_evidence,
               dissociative_site_order_evidence, adiabatic_beds_evidence, finite_cylinder_evidence,
               semibatch_absorption_evidence, isothermal_autocatalytic_stability_evidence, fixed_pellet_film_evidence,
               pfr_pressure_scaling_evidence, spherical_size_film_evidence,
               delayed_rectangular_tracer_evidence, adsorption_temperature_order_evidence, minimum_fluidization_evidence)
    return [result for method in methods if (result := method(question))]


def build_prompt(question, selected, concise, evidence=None):
    sources = '\n\n'.join(f'[{e["id"]}] {e["path"]}（{KIND_LABEL[e["kind"]]}）\n{entry_context(e)}' for e in selected)
    instructions = QUICK if concise else DETAILED
    prompt = f'本地资料：\n{sources or "未检索到对应资料"}\n\n题目：{question}'
    style = question_style(question)
    focus = proof_focus(question) if not style else ''
    if focus:
        prompt += '\n\n校核提示：'+focus
    if evidence is None:
        evidence = local_evidence(question)
    if evidence:
        prompt += '\n\n本机独立复算：\n'+'\n'.join(evidence)
    return BRIEF_SYSTEMS.get(style,SYSTEM + '\n' + instructions), prompt


def generation_options(messages, context_reserve, model, measured_prompt=None, minimum_context=BASE_CONTEXT):
    if measured_prompt is None:
        prompt_bytes = sum(len(message['content'].encode('utf-8')) for message in messages)
        needed = prompt_bytes // 2 + context_reserve + 384
    else:
        # Same rendered prompt as the first draft, plus a conservatively counted suffix.
        needed = measured_prompt + context_reserve + 128
    context = max(minimum_context, BASE_CONTEXT, 512 * ((needed + 511) // 512))
    return {**runner_options(model, context), 'num_predict': -1, 'temperature': 0}


TERMINAL_CONTROLS = re.compile(r'[\x00-\x08\x0b-\x1f\x7f-\x9f\u202a-\u202e\u2066-\u2069]')


class ModelProgress:
    interval = 12

    def __init__(self, terminal, content_label='答卷正文', check_label='校核答卷', show_thinking=True):
        self.terminal = terminal
        self.content_label = content_label
        self.check_label = check_label
        self.show_thinking = show_thinking
        self.stop = Event()
        self.lock = Lock()
        self.started = time.monotonic()
        self.latest = self.started
        self.phase = '等待 Ollama 返回'
        self.body = 0
        self.open_line = False

    def line(self, message):
        if self.open_line:
            self.terminal.write('\n')
            self.open_line = False
        print(message, file=self.terminal, flush=True)

    def pulse(self):
        while not self.stop.wait(self.interval):
            now = time.monotonic()
            with self.lock:
                if self.phase=='思考' and now-self.latest<self.interval:
                    continue
                detail = f'，已收到 {self.body} 字' if self.body else ''
                phase = '等待模型继续思考' if self.phase=='思考' else self.phase
                self.line(f'[{int(now-self.started)} 秒] {phase}{detail}。')

    def __enter__(self):
        self.line('正在等待本机 Ollama 返回…')
        self.worker = Thread(target=self.pulse, daemon=True)
        self.worker.start()
        return self

    def __exit__(self, *_):
        self.stop.set()
        self.worker.join()
        if self.open_line:
            print(file=self.terminal, flush=True)

    def receive(self, message):
        thought = TERMINAL_CONTROLS.sub('',message.get('thinking') or '')
        content = message.get('content') or ''
        with self.lock:
            self.latest = time.monotonic()
            if thought:
                if self.phase!='思考':
                    self.line('本机模型思考草稿（未经校核）' if self.show_thinking else '本机模型正在思考…')
                    self.phase = '思考'
                if self.show_thinking:
                    self.terminal.write(thought)
                    self.terminal.flush()
                    self.open_line = not thought.endswith('\n')
            if content:
                receiving = '接收'+self.content_label
                if self.phase!=receiving:
                    self.line('正在'+receiving+'…')
                    self.phase = receiving
                self.body += len(content)

    def checking(self):
        with self.lock:
            self.phase = self.check_label
            self.line('模型生成已结束，正在'+self.check_label+'…')


OLLAMA_INPUT_OVERFLOW = re.compile(
    r'request \((\d+) tokens\) exceeds the available context size \((\d+) tokens\)',re.I)


def filled_context(payload, usage):
    if usage.get('done_reason')=='input_length':
        return True
    if usage.get('done_reason')!='length':
        return False
    size = payload.get('options',{}).get('num_ctx')
    prompt,generated = (usage.get(key) for key in ('prompt_eval_count','eval_count'))
    return all(type(value) is int and value>0 for value in (size,prompt,generated)) and prompt+generated>=size-4


def critical_memory_pressure():
    if not APPLE_SILICON:
        return False
    try:
        pressure = subprocess.check_output(['/usr/sbin/sysctl','-n','kern.memorystatus_vm_pressure_level'],
                                           text=True,stderr=subprocess.DEVNULL,timeout=2)
    except (OSError,subprocess.SubprocessError):
        return False
    return pressure.strip()=='4'


def expanded_context_options(payload, input_tokens=0):
    """Try the next measured window only after Ollama confirms exhaustion."""
    if payload['model'].casefold()!=MODEL.casefold():
        return None
    current = payload['options']['num_ctx']
    size = next((limit for limit in EXTENDED_CONTEXT_BATCHES if limit>max(current,input_tokens)),None)
    if size is None:
        return None
    if critical_memory_pressure():
        print('系统内存压力过高，本轮暂停继续扩大上下文。', flush=True)
        return None
    return {**runner_options(payload['model'],size),'num_predict':-1,'temperature':0}


def receive_model_text(payload, terminal=None, *, content_label='答卷正文', check_label='校核答卷', show_thinking=True):
    chunks = []
    progress = ModelProgress(terminal, content_label, check_label, show_thinking) if terminal is not None else nullcontext()
    with progress as stage:
        with local_post('chat', payload) as response:
            for line in response:
                if not line.strip():
                    continue
                try:
                    item = json.loads(line)
                except (UnicodeError, json.JSONDecodeError) as error:
                    raise RuntimeError('模型返回了不完整的 JSON 数据') from error
                if 'error' in item:
                    raise RuntimeError(item['error'])
                message = item.get('message',{})
                if stage:
                    stage.receive(message)
                chunks.append(message.get('content',''))
                if item.get('done'):
                    break
            else:
                raise RuntimeError('没有收到生成完成信号')
        if stage:
            stage.checking()
    usage = {key:item.get(key) for key in ('done_reason','prompt_eval_count','eval_count')}
    return ''.join(chunks).strip(), usage


def read_draft(payload, citations, question="", evidence=(), *, terminal=None, preview_body=None):
    style = question_style(question)
    try:
        raw, usage = receive_model_text(payload, terminal, show_thinking=not style)
    except HTTPError as error:
        if error.code!=400:
            raise
        with error:
            body = error.read()
        oversized = OLLAMA_INPUT_OVERFLOW.search(body.decode(errors='replace'))
        if not oversized:
            raise HTTPError(error.url,error.code,error.msg,error.hdrs,BytesIO(body)) from error
        submitted,available = map(int,oversized.groups())
        return ('',[],[f'完整输入需 {submitted} token，Ollama 当前窗口为 {available} token'],
                {'done_reason':'input_length','prompt_eval_count':submitted,'eval_count':0})
    # Ignore text after the requested closing line, while checking the transport status independently.
    marker = DRAFT_END_LINE.search(raw) if 'format' not in payload else None
    if marker:
        raw = raw[:marker.start()].rstrip()
    lines, arithmetic, warnings = [], [], []
    if style:
        content, invalid = brief_lines(raw,question,style)
    elif payload.get('format') in (PROOF_FORMAT, FULL_PROOF_FORMAT):
        content, invalid = proof_lines(raw, payload['format'])
    else:
        content, invalid = text_proof_lines(raw)
    if preview_body is not None and raw:
        visible = '\n'.join(content) if style or content and raw.lstrip().startswith('{') else raw
        preview_body[:] = [TERMINAL_CONTROLS.sub('',visible)]
    if invalid:
        warnings.append(invalid)
    for line,following in zip(content,[*content[1:],'']):
        rendered, checks, issues = review_line(line, citations, following)
        lines.append(rendered)
        arithmetic.extend(checks)
        warnings.extend(issues)
    if not raw:
        warnings.append('没有有效正文')
    reason = usage['done_reason']
    if filled_context(payload,usage):
        warnings.append(f'上下文已满（{payload["options"]["num_ctx"]} token），答卷未完成')
    elif reason == 'length':
        warnings.append('推理引擎提前结束，答卷未完成')
    elif reason != 'stop':
        warnings.append('推导未完成，模型结束原因 ' + str(reason))
    rendered = '\n'.join(lines)
    warnings.extend(adjacent_radical_issues(lines))
    warnings.extend(assumption_issues(question,rendered,raw))
    warnings.extend(stated_reaction_issues(question,raw))
    warnings.extend(stated_input_quantity_issues(question,raw))
    if evidence:
        if style:
            conclusion = '\n'.join(lines[1:])
        elif lines and lines[0].startswith('结论  '):
            conclusion = lines[0]
        elif '结论' in lines and '复核' in lines:
            conclusion = '\n'.join(lines[lines.index('结论')+1:lines.index('复核')])
        else:
            conclusion = ''
        warnings.extend(fixed_bed_conclusion_issues(evidence,conclusion))
        warnings.extend(reversible_conclusion_issues(evidence,conclusion))
        warnings.extend(computed_conclusion_issues(evidence,conclusion))
        warnings.extend(rate_interpolation_issues(evidence,raw))
        warnings.extend(mixing_basis_issues(evidence,raw))
        warnings.extend(marked_chart_conclusion_issues(evidence,conclusion))
        warnings.extend(sealed_batch_basis_issues(evidence,raw))
        warnings.extend(closed_conversion_issues(evidence,conclusion,rendered))
        warnings.extend(half_life_fit_issues(evidence,raw))
        warnings.extend(pore_volume_equation_issues(evidence,raw))
    if conclusion_warning(rendered):
        warnings.append('草稿撤回了自己的结论，缺少一致的答案。请用所列课程公式复算。')
    return rendered, list(dict.fromkeys(arithmetic)), list(dict.fromkeys(warnings)), usage


NUMBERED_ITEM = re.compile(r'(?:^|(?<=[;；]))[ \t]*(?:[(（](\d+)[)）]|(\d+)[.、](?!\d))[ \t]*',re.M)
INLINE_ITEM = re.compile(r'(?:^|(?<=[;；:：。]))[ \t]*(?:[(（](\d+)[)）]|(\d+)[.、](?!\d))[ \t]*',re.M)
PART_DEPENDENCIES = re.compile(r'(?:前一|上一|前|上|上一小|前一小)问|(?:前面|上述|前一问)的?(?:结果|结论)'
                               r'|第\s*[一二三四五六七八九十\d]+\s*小?问|沿用(?:上|前)|步骤[一二三四五\d]+的结果')
DECLARED_INDEPENDENCE = re.compile(
    r'(?:各|每(?:一)?|以下(?:的)?(?:[两三四五六七八九]|\d+\s*个)?|[两三四五六七八九])'
    r'\s*(?:个)?(?:小问|子题|题目)\s*(?:均|是|可)?\s*(?:相互|彼此|互相)?\s*(?:独立|互不依赖)'
)
PART_LOCAL_WARNING = ('暂不能求得可靠数值','题目单位待核对')


def numbered_independent_parts(question, *, scoped=False):
    marks = list((INLINE_ITEM if scoped else NUMBERED_ITEM).finditer(question))
    if len(marks)<2 or any(int(mark[1] or mark[2])!=index for index,mark in enumerate(marks,1)):
        return []
    shared = question[:marks[0].start()]
    parts = []
    for index,mark in enumerate(marks):
        end = marks[index+1].start() if index+1<len(marks) else len(question)
        text = question[mark.end():end].strip()
        request = text if scoped else text[:72]
        if not re.search(r'求|计算|判断|证明|写出|推导|说明|比较|给出',request) or PART_DEPENDENCIES.search(text):
            return []
        parts.append(shared+(text.rstrip('；;').rstrip() if scoped else question[mark.start():end]))
    return parts


def independent_part_plan(question):
    mark = INLINE_ITEM.search(question)
    if not mark:
        return [],False
    introduction = question[:mark.start()]
    if (re.search(r'不(?:是|能)?独立|小问[^。\n]{0,12}相互依赖',introduction) or
            re.search(r'均(?:用|参见).{0,12}(?:后附|下表)|共用.{0,12}(?:后附|下表)|同上(?:一|一小|问|表)|'
                      r'按相同工况.{0,8}再求|除.{0,6}外其余条件(?:相同|不变)|根据上述',question)):
        return [],False
    return numbered_independent_parts(question,scoped=True),bool(DECLARED_INDEPENDENCE.search(introduction))


def deterministic_answer(question, verified_route):
    result = (advanced_question(question) or reaction_question(question) or
              natural_solution(question) or exact_answer(question))
    return result or (verified_problem_answer(question) if verified_route else None)


def answer_independent_parts(parts, computed, supplied_sources, model, concise, terminal, pending):
    count = sum(bool(value and not value.startswith(PART_LOCAL_WARNING)) for value in computed)
    status = f'，已由本机计算 {count} 问' if count else ''
    print(f'按题号解答 {len(parts)} 个独立小问{status}。',flush=True)
    library = None

    def part_sources(question):
        nonlocal library
        if supplied_sources is not None:
            return supplied_sources
        if library is None:
            library = Library()
        return library.search(question)

    passed = True
    for index,(part,result) in enumerate(zip(parts,computed),1):
        print(f'\n### 第 {index} 小问',flush=True)
        if result is not None:
            print(result)
            if result.startswith(PART_LOCAL_WARNING):
                passed = False
            continue
        if index>1 and critical_memory_pressure():
            print(f'系统内存压力过高，从第 {index} 小问起暂缓模型推理。',flush=True)
            return False
        rejected = [] if pending is not None else None
        complete = answer(part, lambda: part_sources(part), model, concise, verified_route=True,
                          terminal=terminal, pending=rejected)
        if rejected:
            pending.append(f'### 第 {index} 小问\n'+'\n'.join(rejected))
        if not complete:
            passed = False
    return passed


def answer_numbered_parts(retry, original_messages, citations, parts, terminal, preview_body):
    """Give each recognizable independent question a fresh, fully sourced request."""
    print(f'整题占满单次窗口，按编号分别推导 {len(parts)} 个小问。',flush=True)
    accepted, checks, issues, rejected = [], [], [], []
    for index,part in enumerate(parts,1):
        if index>1 and critical_memory_pressure():
            issues.append(f'系统内存压力过高，从第 {index} 小问起暂停')
            break
        print(f'正在推导第 {index} 小问。',flush=True)
        focus = (f'\n\n本轮只完成原题第 {index} 小问。上面保留整题和全部参考资料。'
                 '写出本小问的结论、决定性等式和一次复核。')
        evidence = local_evidence(part)
        if evidence:
            focus += '\n本小问本机独立复算：\n'+'\n'.join(evidence)
        messages = [original_messages[0],dict(original_messages[-1],content=original_messages[-1]['content']+focus)]
        request = dict(retry,messages=messages,keep_alive='1m' if index<len(parts) else 0)
        raw = [] if preview_body is not None else None
        try:
            text, verified, problems, _ = read_draft(request,citations,part,evidence,
                                                     terminal=terminal,preview_body=raw)
        except (OSError,RuntimeError) as error:
            if isinstance(error,HTTPError):
                error.close()
            issues.append(f'从第 {index} 小问起运行中断，{error}')
            break
        heading = f'### 第 {index} 小问\n'
        if problems:
            issues.append(f'第 {index} 小问：'+'，'.join(problems))
            if raw:
                rejected.append(heading+raw[0])
            continue
        accepted.append(heading+text)
        checks.extend(verified)
    if preview_body is not None:
        preview_body[:] = ['\n\n'.join(rejected)] if rejected else []
    return '\n\n'.join(accepted),list(dict.fromkeys(checks)),issues


def verified_problem_answer(question):
    """Return a complete derivation for an explicitly supported physical specification."""
    proof = photo_exercise_answer(question) or course_calculation(question) or course_problem_answer(question)
    if proof:
        return proof
    q = unicodedata.normalize('NFKC',question).lower()
    if re.search(r'另(?:求|算|计|给|问|推导)|另外|顺便|再(?:求|算|计算|比较)|还(?:要|算|求|请)|'
                 r'画出|绘制|编程|生成代码|实验方案|改变工况',q):
        return None
    modes = (
        (minimum_fluidization_evidence, (r'(?:临界|初始|最小|起始)流化',r'质量分[数率]'),
         r'计算床高|求床层压降|床径|终端速度|带出速度|相对误差|流化数'),
        (autocatalytic_combination_evidence, ('自催化','分界|切换','次序|顺序','最小|最短'),
         r'反应器几何|总体积|总容积|直径|管长|额外换热'),
        (closed_dispersion_evidence, ('闭式','方差',r'\bpe\b','转化率','边界'),
         r'沿程浓度|浓度分布|浓度剖面|示踪函数|过渡响应|开式|阶跃曲线'),
        (slow_absorption_evidence, (r'\bha\b','主体','界面','宏观耗率|宏观速率',
                                   '准稳态|稳态','液体不进不出|无液体进出|液相无进出流'),
         r'历时|变化曲线|重新设计|给出传质面积|膜内增强因子为多少'),
        (reversible_batch_evidence, ('动态方程|微分方程','常数','净消耗速率|净速率式','平衡'),
         r'何时|所需时间|所需时刻|反应器体积|体积随|热量'),
        (half_life_pressure_evidence, ('半衰期','一元|趋势线','斜率','级数'),
         r'活化能|指前因子|求各自的级数|求正逆常数|求速率常数'),
        (knudsen_sphere_evidence, ('球形','体积基准|k_?v','有效扩散系数','有效因子'),
         r'浓度分布|温度分布|非等温|有外膜|压降|固体质量'),
        (batch_volume_comparison_evidence, ('封闭','恒压','恒容',r'dx\s*/\s*dt','之比|比值|比例'),
         r'求.*(?:反应时间|完成时间|物料温升)|所需时间|温度随|物料出流'),
        (molecular_pore_diffusion_evidence, ('平均孔径','有效扩散系数','分子扩散','knudsen|克努森'),
         r'温度分布|反应速率|有效因子|床层|原料分压'),
        (fluidized_bed_height_evidence, ('浓相','稀相','高度','适用|用途|核对'),
         r'压降|产量|传热系数|停留时间|气泡尺寸|工况最优'),
        (instantaneous_absorption_evidence, ('反应面','液膜','通量','纯物理吸收'),
         r'反应器体积|总液体流量|液相出料|填料塔高度|总体积'),
        (reversible_pressure_fit_evidence, ('平衡分压','含截距|带截距|保留截距','转化.*(?:时刻|时间)','两常数|常数'),
         r'求出平衡分压|拟合平衡分压|总压曲线|压力突变|估计误差|置信区间|绘图|活化能'),
        (reversible_pressure_temperature_evidence, ('固定转化率','驻点','无约束','平衡温度','最优温度','净速率'),
         r'完整曲线|轨迹|换热面积|最佳进料温度|多个转化率|求沿程|随转化率的图'),
        (coupled_pellet_evidence, ('上界','有效因子','等温','温度和浓度的内部分布关系','活化能'),
         r'求出?实际(?:温度|冷却量|升温量|有效因子)|求出?沿半径|中心温度为多少|实际浓度|数值解|求解联立分布'),
        (slow_surface_adsorption_evidence, ('位点衡算|位点守恒','消去覆盖度','分压式','净速率为零'),
         r'浓度形式|总平衡常数|表观活化能|级数|吸附量|选择性|不同覆盖度条件'),
        (marked_rate_chart_evidence, ('已核对','速率为零|零速率','最大速率点','相交'),
         r'定量速率|浓度值|单位长度|冷却量|比例尺|横坐标值|纵坐标值'),
        (initial_adsorption_fit_evidence, ('两者|候选','初速','拟合','范围'),
         r'配置信区间|标准差|误差条|活化能|比表面积|积分吸附量'),
        (three_phase_bed_evidence, ('三相','物料衡算','转化率','极限'),
         r'k_?bc\s*(?:→∞|趋于无穷)|优化流化|反应器直径|浓度剖面|单独气泡生成|反算'),
        (reversible_gas_basis_evidence, ('组分分压式','总压','摩尔分率','初始浓度','总压加倍|压力加倍|增加一倍'),
         r'求.*(?:反应时间|反应器体积|最优压强|平衡转化率|逆反应常数)|压力剖面|换热'),
        (compare_rate_interpolation_evidence, ('间歇','分别|两种','时间','大小关系|比较|哪个较大'),
         r'求釜容|平推流体积|变温|测量误差|拟合级数|求活化能|反算速率方程'),
        (series_tank_bypass_evidence, ('未衰减分率','最低|最小','容积分配','去除率','总容积'),
         r'需要多大|算出最小总容积|反算|流动模型|容积的函数图|多釜|第三釜|半衰期分布'),
        (equal_feed_pulse_evidence, ('凝集|离析|隔离流','归一|面积','平均停留时间','转化率','浓度','平推|pfr','全混|cstr'),
         r'方差|偏差|Pe\b|峰值时刻|阶跃|最大混合|轴向扩散|逐点 E|给定时刻的 F'),
        (ideal_rtd_tail_evidence, ('pfr|平推','cstr|全混','一般','证明'),
         r'计算方差|求方差|变异系数|回流|联立反应|绘制|脉冲数据|拟合'),
        (dissociative_site_order_evidence, ('位点衡算','消去覆盖度','表观级数','倍数','理由|为何'),
         r'负级数|求活化能|速率常数是多少|求平衡转化率|第三类位点|非稳态'),
        (adiabatic_beds_evidence, ('入口温度','转化率','质量|装量','积分','排序|顺序'),
         r'床层直径|床长|停留时间|平衡转化|最优温度|级间传热量|沿床压降'),
        (finite_cylinder_evidence, ('体积本征常数|k_?v','特征长度','模数','效率因子|有效因子','适用范围|适用条件'),
         r'绘制|实测效率|轴向剖面|径向剖面|实际中心浓度|颗粒数|外膜传质系数|反应器直径'),
        (semibatch_absorption_evidence, ('hatta|\bha\b','反应时间','年批数','设备容积'),
         r'求增强因子|床层高度|液膜厚度|气体进料量|反求最佳|改变气含率'),
        (isothermal_autocatalytic_stability_evidence, ('动态衡算','稳态','稳定','启动'),
         r'多久|达到.{0,10}时间|失稳时间|求时间解析解|画相图|精确扰动轨迹'),
        (fixed_pellet_film_evidence, ('质量基准','表面浓度','宏观','速率倍数','无穷大'),
         r'消去有效因子|反推粒径|求颗粒温度|传热系数|轴向分布|床层体积'),
        (pfr_pressure_scaling_evidence, (r'f_?t\s*/\s*f_?t0',r'c_?a\s*/\s*c_?a0','体积之比','分别'),
         r'绝对体积|求出新旧体积各|管径|管长|流速场|可压缩动力学|温度变化|原料含有产物'),
        (spherical_size_film_evidence, ('新的','宏观耗率倍数','质量基准','膜与颗粒衡算'),
         r'求温升|最优粒径|颗粒内温度|本征常数是多少|颗粒寿命|等温性判断'),
        (delayed_rectangular_tracer_evidence, ('分段','峰值时刻','浓度','面积','证明'),
         r'方差|平均停留时间|转化率|卷积核|恢复时间|总示踪剂质量|初始浓度非零'),
        (adsorption_temperature_order_evidence, ('局部.*级数','表观活化能','覆盖度','符号'),
         r'求.*(?:速率常数|实际温度|最优|指前因子)|反拟合|拟合.*数据|测定.*活化能|求.*覆盖率'),
    )
    for method,requested,unsupported in modes:
        if all(re.search(term,q) for term in requested) and not re.search(unsupported,q):
            proof = method(question)
            if not proof:
                continue
            if method is slow_absorption_evidence and 'R_A=' not in proof:
                continue
            if method is semibatch_absorption_evidence and '设备容积 V=' not in proof:
                continue
            return '本机独立推导\n'+proof
    return None


def answer(question, results, model, concise, *, verified_route=False, terminal=None, pending=None):
    attachment = attachment_key(question)
    key = teacher_key(question)
    style = question_style(question)
    computed = None
    parts,independent = (independent_part_plan(question)
                         if verified_route and not style and not (attachment or key) else ([],False))
    part_sources = None if callable(results) else results
    if parts:
        candidates = [deterministic_answer(part,True) for part in parts]
        validated = [value and not value.startswith(PART_LOCAL_WARNING) for value in candidates]
        if all(validated) or independent and any(validated):
            return answer_independent_parts(parts,candidates,part_sources,model,concise,terminal,pending)
    if not attachment and not key:
        if style and verified_route:
            brief = course_problem_answer(question)
            if brief:
                print(brief)
                return True
        computed = deterministic_answer(question,verified_route)
        if computed and not style:
            print(computed)
            return True
    if callable(results):
        results = results()
    if attachment:
        if results:
            print_entries(results)
        else:
            print('这道题尚无核录条目。可打开课程资料中的《用户提供的课后答案参考.pdf》，按附件自己的题号查原页。')
        return True
    if key:
        reference = next((e for e in results if e['kind'] == 'teacher' and e['id'] == key), None)
        if reference:
            print_entries([reference])
        else:
            print('本机教师答案库中没有这个题号。可输入 /原解 查看已收录的题目。')
        return True
    formula_id = verified_formula(question)
    reference = next((e for e in results if e['id'] == formula_id), None)
    if reference and not style:
        print_entries([reference])
        return True

    selected = select_context(results, concise, question)
    if style and reference and reference not in selected:
        selected = [reference,*selected[:2]]
    evidence = local_evidence(question)
    if style and computed and computed not in evidence:
        evidence.insert(0,computed)
    system, prompt = build_prompt(question, selected, concise, evidence)
    messages = [{'role': 'system', 'content': system}, {'role': 'user', 'content': prompt}]
    payload = {'model': model, 'messages': messages, 'stream': True, 'think': True, 'truncate': False,
               'keep_alive': KEEP_ALIVE,
               'options': generation_options(messages, FIRST_DRAFT_CONTEXT_RESERVE, model)}
    citations = {'['+e['id']+']' for e in selected}
    if style:
        print(f'\n{model} 正在核对{BRIEF_NAMES[style]}，可按 Control+C 返回。',flush=True)
    else:
        print(f'\n{model} 推导草稿。已开启思考模式，正在用本地资料推导并检查输出，可按 Control+C 返回。', flush=True)
    if selected and not style:
        print('送入模型的资料  ' + '、'.join(f'[{e["id"]}] {e["path"]}' for e in selected), flush=True)
    preview_body = [] if pending is not None else None
    try:
        ensure_ollama()
        rendered, checks, issues, usage = read_draft(payload, citations, question, evidence,
                                                     terminal=terminal, preview_body=preview_body)
        if (parts and independent and usage['done_reason']=='length' and filled_context(payload,usage)
                and not critical_memory_pressure()):
            print('整题占满上下文，按可独立求解的小问接着处理。',flush=True)
            return answer_independent_parts(parts,candidates,part_sources,model,concise,terminal,pending)
        if issues:
            prefix = ('完整题干需要更多上下文' if usage['done_reason']=='input_length'
                      else '正在补全答卷' if style else '重新推导，首稿待核对')
            print(prefix+'  '+'、'.join(issues),flush=True)
            guidance = BRIEF_SYSTEMS.get(style, '按结论、推导、复核三个标题依次作答。结论按小问给出各项所求，'
                                         '推导核对题面给定的量、上下标和单位后列必要衡算与代入，最后回代一次。')
            correction = '\n上一版答卷有以下问题。'+'、'.join(issues)+'。'+guidance
            retry_messages = [messages[0], {'role': 'user', 'content': prompt+correction}]
            context_reserve = RETRY_CONTEXT_RESERVE
            measured = None
            first_options = payload['options']
            on_metal = 'num_gpu' in first_options
            first_context = first_options['num_ctx']
            prompt_tokens = usage.get('prompt_eval_count')
            if model.casefold() == MODEL.casefold() and type(prompt_tokens) is int and prompt_tokens > 0:
                measured = prompt_tokens + len(correction.encode('utf-8'))
                if APPLE_SILICON and on_metal and first_context==METAL_CONTEXT:
                    space = METAL_CONTEXT-measured-128
                    context_reserve = max(context_reserve,min(MAX_METAL_RETRY_CONTEXT_RESERVE,space))
            keep_context = first_context if first_context<=LONG_METAL_CONTEXT else BASE_CONTEXT
            exhausted = filled_context(payload,usage)
            if exhausted:
                keep_context = first_context+512
            options = generation_options(retry_messages, context_reserve, model, measured, keep_context)
            if exhausted and model.casefold()==MODEL.casefold() and options['num_ctx']>max(EXTENDED_CONTEXT_BATCHES):
                options = {**runner_options(model,max(EXTENDED_CONTEXT_BATCHES)),'num_predict':-1,'temperature':0}
            if not on_metal:
                options.pop('num_gpu', None)
                if options['num_ctx']<min(EXTENDED_CONTEXT_BATCHES):
                    options.pop('num_batch', None)
            minimum = max(first_context,prompt_tokens) if usage['done_reason']=='input_length' else first_context
            retry = payload
            unsafe_expansion = exhausted and options['num_ctx']>LONG_METAL_CONTEXT and critical_memory_pressure()
            if not unsafe_expansion and (not exhausted or options['num_ctx']>minimum):
                retry = dict(payload,messages=retry_messages,options=options)
                if options['num_ctx']>LONG_METAL_CONTEXT:
                    retry['keep_alive'] = 0
                rendered, checks, issues, usage = read_draft(retry, citations, question, evidence,
                                                             terminal=terminal, preview_body=preview_body)
            while filled_context(retry,usage):
                input_tokens = usage['prompt_eval_count'] if usage['done_reason']=='input_length' else 0
                expanded = expanded_context_options(retry,input_tokens)
                if expanded is None:
                    break
                current = retry['options']['num_ctx']
                status = '完整题干超过' if input_tokens else '已用满'
                print(f'{status} {current} token。保留题干和参考资料，扩到 {expanded["num_ctx"]} token 再推导。',
                      flush=True)
                # Reuse the original data and formula evidence. Avoid replaying a truncated draft.
                compact = '\n上一稿用完了上下文。'+BRIEF_SYSTEMS.get(
                    style, '每个小问都列出最终结果、适用条件和决定性代入。只写必要等式和一次独立复核。')
                retry = dict(payload, messages=[messages[0], {'role':'user','content':prompt+compact}],
                             options=expanded, keep_alive=0)
                rendered, checks, issues, usage = read_draft(retry, citations, question, evidence,
                                                             terminal=terminal, preview_body=preview_body)
            if not style and usage['done_reason']=='length' and filled_context(retry,usage) and not critical_memory_pressure():
                parts = numbered_independent_parts(question)
                if parts:
                    rendered,checks,issues = answer_numbered_parts(retry,messages,citations,parts,
                                                                    terminal,preview_body)
                    if rendered and issues:
                        print('以下小问已经完成并通过本机检查。')
                        print(rendered)
        if style=='short' and issues==[SHORT_TOO_LONG] and rendered:
            # A complete, checked answer remains available after one format-only rewrite.
            issues = []
        if issues:
            if preview_body:
                pending.extend(preview_body)
            print('此稿仍待核对  ' + '、'.join(issues))
            if evidence and not style:
                print('下面是本机能独立核对的计算结果。')
                print('\n'.join(evidence))
        if rendered and not issues:
            print(rendered)
        if checks and not issues and not style:
            print('已复算的算式  ' + '；'.join(checks))
        if rendered and not issues and not style:
            print('模型推导草稿，选式、适用条件及各小问尚需独立核对。')
        if selected and style:
            print('依据 '+'、'.join(f'[{e["id"]}]' for e in selected))
        elif selected:
            for entry in selected:
                print(f'[{entry["id"]}] {entry["path"]} | {entry["ref"] or HANDBOOK}')
        return not issues
    except HTTPError as error:
        with error:
            print('\nOllama 返回错误：' + error.read().decode('utf-8', errors='replace'))
    except (URLError, TimeoutError, RuntimeError, OSError) as error:
        print(f'\nOllama 调用中断：{error}')
    if preview_body:
        pending.extend(preview_body)
    if evidence and not style:
        print('下面是本机能独立核对的计算结果。')
        print('\n'.join(evidence))
    if not style:
        print_entries(results[:3])
    return False


def capture_reply(write_reply, *args, **kwargs):
    terminal = sys.stdout

    class ReplyTranscript(StringIO):
        def write(self, text):
            terminal.write(text)
            return super().write(text)

        def flush(self):
            terminal.flush()

    with ReplyTranscript() as transcript, redirect_stdout(transcript):
        write_reply(*args, **kwargs)
        return transcript.getvalue()


def capture_answer(question, library, model, concise):
    pending = []
    reply = capture_reply(answer, question, lambda: library.search(question), model, concise,
                          verified_route=True, terminal=sys.stdout, pending=pending)
    return question,reply,pending[0] if pending else ''


def choose_question_image():
    result = subprocess.run(['/usr/bin/osascript', '-e', IMAGE_CHOOSER],
                            capture_output=True, text=True)
    if result.returncode:
        if '(-128)' in result.stderr:
            return None
        raise ValueError('无法打开文件选择器。请在 /图 后拖入图片文件。')
    return result.stdout.rstrip('\r\n')


def transcribe_question_image(image, model, terminal):
    messages = [
        {'role': 'system', 'content': IMAGE_TRANSCRIPTION},
        {'role': 'user', 'content': '请逐项转录这张题图，待我核对。', 'images': [image]},
    ]
    payload = {'model': model, 'messages': messages, 'stream': True, 'think': True, 'truncate': False,
               'keep_alive': KEEP_ALIVE, 'options': generation_options(messages, FIRST_DRAFT_CONTEXT_RESERVE, model)}
    ensure_ollama()
    draft, usage = receive_model_text(payload, terminal, content_label='图片转录',
                                      check_label='检查转录完成状态')
    draft = TERMINAL_CONTROLS.sub('', draft).strip()
    if filled_context(payload,usage):
        print('上下文已满。请检查并补全转录草稿。')
    elif usage['done_reason']!='stop':
        print('转录提前结束。请检查并补全转录草稿。')
    return draft


def edit_transcription(draft):
    with TemporaryDirectory(prefix='反应工程转录-') as directory:
        path = Path(directory)/'图片转录.txt'
        path.write_text(draft+'\n', encoding='utf-8')
        subprocess.run(['/usr/bin/open', '-t', str(path)], check=True, capture_output=True)
        input('在文本编辑器中修改并保存，再回到此窗口按回车。')
        return path.read_text(encoding='utf-8')


def confirm_transcription(draft, reread=None):
    def show_draft():
        print('\n图片转录草稿，请按原图核对\n'+(draft or '暂未读到文字，可用「修改」或「粘贴」补录。')+'\n')
        for issue in fixed_bed_ocr_issues(draft):
            print(issue)

    show_draft()
    choices = '确认 / 修改 / 粘贴 / 取消'
    if reread:
        choices = '确认 / 修改 / 粘贴 / 模型重读 / 取消'
    while True:
        choice = input(f'图片核对（{choices}）> ').strip()
        if choice == '取消':
            return None
        if choice == '确认':
            if draft:
                return draft
            print('请先补入题目文字，再确认。')
            continue
        try:
            if choice == '修改':
                edited = edit_transcription(draft)
            elif choice == '粘贴':
                edited = subprocess.run(['/usr/bin/pbpaste'], capture_output=True, text=True, check=True).stdout
            elif choice == '模型重读' and reread:
                print('正在用本机 Gemma 重新读取图片。', flush=True)
                edited = reread()
            else:
                print(f'请选择 {choices}。')
                continue
        except (OSError, RuntimeError, ValueError, subprocess.CalledProcessError) as error:
            print(f'未能读取修改内容。{error}')
            continue
        revised = TERMINAL_CONTROLS.sub('', edited).strip()
        if not revised:
            print('未收到有效文字，请重新编辑或粘贴。')
            continue
        draft = revised
        show_draft()


def main():
    parser = argparse.ArgumentParser(description='在本机使用 Gemma 和反应工程课程资料')
    modes = parser.add_mutually_exclusive_group()
    modes.add_argument('--查资料', dest='search')
    modes.add_argument('--原解', dest='reference', nargs='?', const='')
    modes.add_argument('--课件', dest='slide')
    modes.add_argument('--问', dest='question')
    modes.add_argument('--快答', dest='quick')
    modes.add_argument('--检查', dest='check', action='store_true')
    modes.add_argument('--预热', dest='warm', action='store_true')
    modes.add_argument('--算', dest='calculation')
    modes.add_argument('--回归', dest='regression')
    modes.add_argument('--积分', dest='integral')
    modes.add_argument('--解', dest='solve', nargs='?', const='')
    parser.add_argument('--模型', dest='model', default=MODEL)
    args = parser.parse_args()
    if args.solve is not None:
        return show_solution(args.solve)
    if args.calculation is not None:
        return show_calculation(args.calculation)
    if args.regression is not None:
        return show_table_calculation(args.regression, 'regression')
    if args.integral is not None:
        return show_table_calculation(args.integral, 'integral')
    if args.warm:
        return warm(args.model)
    if args.question or args.quick:
        question = args.question or args.quick
        success = answer(question, lambda: Library().search(question), args.model, bool(args.quick), verified_route=True)
        return 0 if success else 1
    lib = Library()

    if args.check:
        counts = lib.counts
        print(f'课件 {counts["slide"]} 页，课件核录 {counts["slide_verified"]} 条，'
              f'教师参考 {counts["teacher"]} 条，手册 {counts["handbook"]} 段，方法卡 {counts["method"]} 张，'
              f'校核资料 {counts["verified_rule"]} 条。')
        try:
            ensure_ollama()
            if model_present(args.model):
                print(f'Ollama 可用，本地已安装 {args.model}。')
                return 0
            print(f'本地模型列表里找不到 {args.model}。')
        except (URLError, RuntimeError, OSError) as error:
            print(f'Ollama 暂未连接：{error}。原解、课件和数值工具可独立使用。')
        return 1

    if args.reference is not None:
        print_entries(lib.lookup(args.reference, 'teacher'), summary=not args.reference)
        return 0
    if args.slide is not None:
        print_entries(lib.lookup(args.slide, 'slide'))
        return 0
    if args.search:
        print_entries(lib.search(args.search)[:4])
        return 0

    print(f'反应工程离线助手 | {args.model} | 思考模式默认开启')
    print('直接输入题目。/原解 查老师题号。/课件 查 PPT。/解 确定性求解。/算、/回归、/积分 用本地计算器。')
    print('/贴 读取文字。/图 读取图片。/快 简答。/查 查所有资料。/公式 离线预览答卷。/预热 载入模型。/退出 结束。')
    latest, preview_path = None, None
    while True:
        try:
            query = input('\n题目 > ').strip()
            if not query:
                continue
            cmd, _, value = query.partition(' ')
            if cmd in ('/退出', '/quit'):
                return 0
            if cmd == '/公式':
                if latest is None:
                    print('请先输入一道题目，等答卷显示后再输入 /公式。')
                    continue
                from 公式预览 import write_formula_preview
                try:
                    question,reply,pending = latest
                    preview_path = write_formula_preview(question,reply,path=preview_path,pending_draft=pending)
                    subprocess.run(['/usr/bin/open', str(preview_path)], check=True)
                    print('已打开本地公式预览。')
                except (OSError, ValueError, subprocess.CalledProcessError) as error:
                    print(f'公式预览未打开。{error}')
                    if preview_path:
                        print(preview_path)
                continue
            if cmd == '/查':
                print_entries(lib.search(value)[:4])
                continue
            if cmd in ('/原解', '/课件'):
                category = 'teacher' if cmd == '/原解' else 'slide'
                entries = lib.lookup(value, category)
                if value and entries:
                    latest = (query, capture_reply(print_entries, entries), '')
                else:
                    print_entries(entries, summary=not value)
                continue
            if cmd == '/解':
                reply = capture_reply(show_solution, value)
                if value:
                    latest = (query, reply, '')
                continue
            if cmd == '/算':
                show_calculation(value)
                continue
            if cmd in ('/回归', '/积分'):
                show_table_calculation(value, 'regression' if cmd == '/回归' else 'integral')
                continue
            if cmd == '/预热':
                warm(args.model)
                continue
            if cmd in ('/图', '/图模型'):
                try:
                    image_path = value.strip() or choose_question_image()
                    if not image_path:
                        continue
                    path, _ = question_image_path(image_path)
                except (OSError, RuntimeError, ValueError) as error:
                    print(f'图片未载入。{error}')
                    continue
                with_model = cmd == '/图模型' or sys.platform != 'darwin'
                method = 'Gemma' if with_model else '本机文字识别'
                print(f'已载入 {path.name}，正在用 {method} 转录。请核对数值、上下标和表格。', flush=True)
                def read_model_image():
                    _, image = load_question_image(str(path))
                    return transcribe_question_image(image, args.model, sys.stdout)

                draft = ''
                try:
                    if not with_model:
                        try:
                            draft = local_image_transcription(path)
                        except RuntimeError:
                            pass
                    if not draft:
                        if not with_model:
                            print('未读出文字，正在改用本机 Gemma 转录。', flush=True)
                        draft = read_model_image()
                except (OSError, RuntimeError, ValueError) as error:
                    print(f'图片转录失败。{error}')
                if not with_model:
                    print('一页有多道题时可用「修改」只保留要解的题。')
                question = confirm_transcription(draft, None if with_model else read_model_image)
                if question is not None:
                    print('已确认文字，开始求解。', flush=True)
                    latest = capture_answer(question,lib,args.model,False)
                continue
            concise = cmd == '/快'
            question = value if concise else query
            if cmd == '/贴':
                copied = subprocess.run(['/usr/bin/pbpaste'], capture_output=True, text=True)
                question = copied.stdout.strip()
                if not question:
                    print('剪贴板没有可读取的文字。')
                    continue
            if question:
                latest = capture_answer(question,lib,args.model,concise)
        except EOFError:
            return 0
        except KeyboardInterrupt:
            print('\n已中止本次操作，可继续提问。')


if __name__ == '__main__':
    sys.exit(main())
