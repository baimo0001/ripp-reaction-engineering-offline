from collections import Counter, defaultdict
import json
import math
from pathlib import Path
import re
import unicodedata

ROOT = Path(__file__).resolve().parent
METHOD_REF = '做题方法.md'
HANDBOOK = '化学反应工程开卷考试手册（作业与例题版）'
ALIASES = {
    'cstr': '全混釜', 'pfr': '平推流', 'rtd': '停留时间分布',
    '全混流': '全混釜', '活塞流': '平推流', '活塞式': '平推流',
    '阿伦尼乌斯': 'arrhenius', '蒂勒': 'thiele', '梯勒': 'thiele',
    '厄贡': 'ergun', '厄根': 'ergun', '朗缪尔': 'langmuir', '跃升示踪': '阶跃示踪',
}
STOP_TERMS = set('什么 如何 怎么 试求 并求 请问 简答 计算 公式 已知 根据 这个 有关 下列 问题 解释 反应 工程 转化 需要 课件 老师 答案 给出 第一 第二 第三 例题'.split())
KIND_WEIGHT = {'teacher': 1.10, 'slide_verified': 1.22, 'verified_rule': 1.25, 'slide': 0.61}
KIND_LABEL = {'teacher': '老师发的作业参考（含注明口径的复算）',
              'slide_verified': '已核录的课件公式或表格',
              'slide': '课件原页文字，图表和上下标需看原页',
              'method': '做题方法', 'handbook': '课程手册', 'verified_rule': '有出处的公式与适用条件'}
BATCH_PRESSURE_CONDITIONS = (
    r'(?s)^(?!.*(?:非恒温|非等温|温度(?:变化|升高|降低)|非恒容|非刚性|不(?:是|为)?恒容|变容|'
    r'容积(?:变化|不恒定)|半间歇|补料|泄漏|开口|(?<!不)(?:恒压|恒总压|定压)|(?<!非)绝热))'
    r'(?=.*(?:总压|全压))(?=.*(?:恒容|刚性))(?=.*间歇)(?=.*(?:气相|气体))'
    r'(?=.*(?:等温|恒温|温度(?:保持)?不变))'
)
THERMAL_STABILITY_CONDITIONS = r'非等温|热稳态|热稳定|热量|能量|换热|散热|恒温夹套|放热|吸热|温度扰动'
TRACER_WINDOW_CONDITIONS = (
    r'(?s)^(?!.*(?:非线性|非恒流|变流量|流量变化|时变系统))'
    r'(?=.*线性时不变)(?=.*示踪)(?=.*阶跃)(?=.*(?:关掉|关断|有限时长|有限注入|矩形脉冲))'
)
COVERAGE_SLOPE_CONDITIONS = (
    r'(?s)^(?!.*(?:内扩散|外扩散|内外扩散|变分压|温压联动|热质传递|解离吸附|竞争吸附))'
    r'(?=.*(?:吸附|表面反应))(?=.*覆盖度)(?=.*表观活化能)(?=.*级数)(?=.*(?:固定|恒定)\s*(?:分压|p_?[a-z]))'
)
PHOTO_CONTEXT = (
    (('可逆酯化|乙酸.*乙醇', '平衡|逆反应', '水|ch3cooh'), ('R-ALBUM-ESTER', 'R-FLOW')),
    (('封闭|闭式边界', '串联', r'\b[ed]_?(?:z|ax)\s*/|\bpe\b'), ('R-BOUNDARY', '102')),
    (('轴向扩散|轴向弥散', '检测点|采样点', '方差'), ('R-ALBUM-SECTIONPULSE',)),
    (('bet|氮.*吸附|n[₂2].*吸附', '单层|比表面积'), ('V6.1-09', 'R-ALBUM-BET')),
    (('逸度', '吸附|表面反应', '初速|初反应速率'), ('R-ALBUM-FUGACITY',)),
    (('缩核|壳层渐进', '灰层', '气膜|阻力'), ('R-ALBUM-SHRINKING', '163', '164')),
    (('多段|[二两三四五]段', '绝热', '固定床|催化剂', '段间|每段'), ('R-ALBUM-BEDSTAGES', 'R-HEAT')),
    (('多孔分布板|气体分布板', '开孔率|孔数|孔径', '流化床'), ('R-ALBUM-DISTRIBUTOR',)),
    (('瞬时反应', '纯水|物理吸收', '气膜|总传质系数', '酸浓度|平台'), ('R-ALBUM-FILMPLATEAU', 'R-FILMRESISTANCE')),
    (('两相均|气液.*全混', '界面|分界面', '吸收速率|吸收通量', '反应速率'), ('R-ALBUM-ABSORPTION',)),
)
PROOF_SOURCE_CONDITIONS = {
    '109': r'串联|循环|回流|管釜',
    '110': r'并联|支路|短路|沟流|死区',
    '137': r'吸附|脱附|覆盖度|位点|langmuir',
    '145': r'吸附|脱附|覆盖度|位点|langmuir|bet',
    '163': r'气固|固相|固体反应物|灰层|缩核|缩粒|反应核',
    '164': r'气固|固相|固体反应物|灰层|缩核|缩粒|反应核',
    'V2.1-05': r'浓度(?:基准|速率式)|分压(?:基准|速率式)|分压.*(?:转为|换算|浓度)|气相.*速率常数',
    'V9.1-10': r'固定床|压降|流阻|ergun',
    'R-CSTRRECYCLE': r'回流|循环',
    'R-CSTRDERIVATIVE': r'隐式求导|dc\s*/\s*dv|体积.{0,12}导数|局部响应',
    'R-TANKEQUALITY': r'等容|等体积|等容积|等分|均分|最优|最小',
    'R-EQUALDESIGN': r'串联|串釜|多釜|两釜',
    'R-BATCHPRESSURE': BATCH_PRESSURE_CONDITIONS,
    'V2.1-31': BATCH_PRESSURE_CONDITIONS,
    'M12': r'(?s)^(?!.*(?:非绝热|非恒容|变容))(?=.*绝热)(?=.*(?:恒容|刚性))',
    'R-REVTRANSIENT': r'(?s)^(?=.*间歇)(?=.*平衡分压)(?=.*(?:趋势线|回归|拟合))',
    'R-PORECOMBINED': r'(?s)^(?=.*分子扩散)(?=.*(?:knudsen|克努森|努森))(?=.*(?:孔径|有效扩散))',
    'R-HEAT': r'绝热|热容|反应焓|反应热|热效应|内能|放热|吸热',
    'R-FILMRESISTANCE': r'气膜|液膜|两膜|双膜|膜阻力|亨利|传质系数',
    'R-INSTANTPLANE': r'(?s)^(?!.*(?:忽略气膜|非瞬时|膜内可逆))(?=.*瞬时)(?=.*反应面)(?=.*气膜)(?=.*液膜)',
    'R-INITIALADSORB': r'(?s)^(?=.*初速)(?=.*覆盖度)(?=.*(?:吸附|均匀位点))',
    'R-COLDMIX': r'(?s)^(?=.*冷料)(?=.*热容流率)(?=.*混合)',
    'R-STABILITY': THERMAL_STABILITY_CONDITIONS,
    '128': THERMAL_STABILITY_CONDITIONS,
    'R-AUTOCATSTABILITY': r'(?s)^(?=.*(?:a\s*\+\s*p|自催化))(?=.*全混)(?=.*(?:稳态|稳定))',
    'R-PELLETFILM': r'(?s)^(?=.*颗粒)(?=.*外膜)(?=.*有效因子)(?=.*质量基准)',
    'R-TRACERWINDOW': TRACER_WINDOW_CONDITIONS,
    'R-COVERAGESLOPE': COVERAGE_SLOPE_CONDITIONS,
    'R-COUPLED': r'物料衡算.*热|温度|能量|热量|热平衡|热态|热容|换热|绝热|吸热|放热|非等温',
    'R-DIFFUSION': r'扩散|外膜|内膜|本征|颗粒传质|粒径',
    'R-GASREACTOR': r'气相|理想气体|气体膨胀|分压',
    'R-PRESSUREEXERCISE': r'压降|流阻|ergun|空塔气速|质量通量',
    'R-PARALLEL': r'平行反应|平行分解|选择性|目的产物|目标产物|副反应',
    'R-SERIES': r'连串|中间产物|逐级反应|[a-z]\s*(?:→|->)\s*[a-z]\s*(?:→|->)\s*[a-z]',
}


def normalize(text):
    text = unicodedata.normalize('NFKC', text).lower()
    for old, new in ALIASES.items():
        text = text.replace(old, new)
    return text


def terms(text):
    norm = normalize(text)
    for word in re.findall(r'[a-z][a-z0-9]+|[\u3400-\u9fff]+', norm):
        if word.isascii():
            if word not in {'mol', 'min', 'frac', 'sqrt', 'mathrm', 'pdf'}:
                yield word
        else:
            for i in range(len(word) - 1):
                pair = word[i:i + 2]
                if pair not in STOP_TERMS:
                    yield pair
    for function in re.finditer(r'(?<![a-z_])[efc]\s*\(\s*[tθ]\s*\)', norm):
        yield re.sub(r'\s+', '', function[0])
    for value in re.findall(r'(?<![a-z\d.])(?:\d+\.\d+|\d{3,})(?![a-z\d.])', norm):
        yield '=' + value.rstrip('0').rstrip('.') if '.' in value else '=' + value


def normalize_id(query):
    key = unicodedata.normalize('NFKC', query).strip().removeprefix('[').removesuffix(']').upper()
    slide_id = re.fullmatch(r'([PV]\d+\.\d+)-(\d{1,2})', key)
    if slide_id:
        return f'{slide_id[1]}-{int(slide_id[2]):02}'
    return key


def teacher_key(question):
    key = normalize_id(question)
    if re.fullmatch(r'T\d{2}-[A-Z0-9]+', key):
        return key
    text = unicodedata.normalize('NFKC', question).strip().rstrip('。?？!')
    text = re.sub(r'^(?:老师(?:发的)?)?\s*作业(?:参考答案|答案)?\s*[:：]?\s*', '', text)
    match = re.fullmatch(r'(?:老师(?:发的)?(?:作业)?(?:参考)?答案\s*)?(?:原题\s*)?第\s*([0-9一二三四五六七八九])\s*章\s*第?\s*(\d{1,2})\s*题(?:的?(?:参考)?(?:答案|原解)(?:是什么)?)?', text)
    if match:
        chapter = '一二三四五六七八九'.find(match[1]) + 1 if not match[1].isdigit() else int(match[1])
        return f'T{chapter:02}-{int(match[2]):02}'
    if re.fullmatch(r'(?:老师(?:发的)?答案\s*)?(?:PPT|课件)\s*3\.3\s*例\s*[1一](?:的?(?:答案|原解))?', text, re.I):
        return 'T03-EX1'
    if re.fullmatch(r'固定床\s*第?\s*[5五]\s*题(?:的?(?:参考答案|答案|原解))?', text):
        return 'T09-05'
    if re.fullmatch(r'第?\s*[3三]\s*章\s*A\s*(?:→|->)\s*3\s*P\s*(?:放大与并联|并联放大)(?:的?(?:答案|原解))?', text, re.I):
        return 'T03-A3P'
    return ''


def attachment_key(question):
    text=unicodedata.normalize('NFKC',question).strip()
    match=re.fullmatch(r'(?:附件|课后参考)\s*(\d{1,2})\s*[-－–]\s*(\d{1,2})',text)
    return f'{int(match[1])}-{int(match[2])}' if match else ''


def balance_source_ids(q):
    """Keep pressure, thermal, and surface derivations on the stated balance basis."""
    if (all(term in q for term in ('全混','稳定','恒密度'))
            and re.search(r'a\s*\+\s*p\s*(?:→|->)\s*2\s*p',q)
            and re.search(r'等温|恒温',q) and not re.search(THERMAL_STABILITY_CONDITIONS,q)):
        return ('R-AUTOCATSTABILITY',)
    if (all(term in q for term in ('颗粒','外膜','准稳态','有效因子','质量基准','表面浓度'))
            and re.search(r'有效因子(?:固定|恒定)',q) and re.search(r'等温|恒温',q)
            and not re.search(r'非等温|热量|传热|反应热|并行反应',q)):
        return ('R-PELLETFILM',)
    if (all(term in q for term in ('球形','外膜','质量基准','体相浓度'))
            and re.search(r'等温|恒温',q) and re.search(r'一级|一阶',q)
            and re.search(r'(?:半径|直径)(?:减半|变为|增为|缩为)',q)
            and not re.search(r'非等温|非一级|外膜可忽略|忽略外膜',q)):
        return ('155','161')
    if ('间歇' in q and '平衡分压' in q and re.search(r'等温|恒温',q)
            and re.search(r'恒容|刚性',q) and re.search(r'⇌|↔|⇄|<=>',q)
            and re.search(r'趋势线|一元回归',q)
            and not re.search(r'非恒|非等温|变容|多元|半间歇|副反应',q)):
        return ('R-REVTRANSIENT',)
    if ('固定转化率' in q and '恒总压' in q and re.search(r'⇌|↔|⇄|<=>|可逆',q)
            and re.search(r'驻点|最优温度|峰温',q) and re.search(r'平衡温度|温区|允许',q)):
        return ('V5.1-17','R-GAS')
    if (all(term in q for term in ('球形','导热','扩散','上界'))
            and re.search(r'吸热|放热|温差|温升|冷却量|非等温',q)
            and not re.search(r'非球形|床层|回流|外膜控制',q)):
        return ('158','R-SHAPE')
    if (all(term in q for term in ('表面反应','位点','快平衡'))
            and re.search(r'唯一(?:的)?慢(?:吸附)?步',q)
            and re.search(r'\(g\)\s*\+\s*\*',q)
            and not re.search(r'解离吸附|另有慢步|多位点|副反应',q)):
        return ('135',)
    if (all(term in q for term in ('分子扩散','孔隙率','比表面积','有效扩散系数'))
            and re.search(r'圆柱(?:形)?孔|孔径',q) and re.search(r'knudsen|克努森|努森',q)
            and not re.search(r'外膜控|表面扩散|孔径分布|非圆柱',q)):
        return ('R-PORECOMBINED',)
    if (all(term in q for term in ('流化床','浓相','稀相','高度'))
            and re.search(r'终速|re_?t|单球',q) and re.search(r'操作[^。]{0,15}(?:气速|re)',q)):
        return ('176','177')
    if (all(term in q for term in ('瞬时','反应面','气膜','液膜','吸收'))
            and re.search(r'界面|亨利',q) and not re.search(r'忽略气膜|非瞬时|膜内可逆',q)):
        return ('R-INSTANTPLANE',)
    if (all(term in q for term in ('理想气体','分压','转化率')) and re.search(r'恒总压|等压',q)
            and re.search(r'摩尔分(?:率|数)',q) and re.search(r'正向|逆向|正逆|⇌|↔',q)
            and not re.search(r'不恒压|非理想|变压|压降',q)):
        return ('R-GAS','V2.1-05')
    if (all(term in q for term in ('初速','覆盖度','快平衡','空位','吸附'))
            and re.search(r'分压|压力',q) and not re.search(r'解离吸附|多层|双位点',q)):
        return ('R-INITIALADSORB',)
    if (all(term in q for term in ('冷料','热容流率','混合','转化率'))
            and re.search(r'级间|间接换热',q)):
        return ('R-COLDMIX',)
    if (all(term in q for term in ('气泡','云层','乳化相','流化床','准稳态'))
            and re.search(r'气泡(?:相)?(?:按|作|为)平推',q)):
        return ('179',)
    return ()


def topic_sources(question):
    """Prefer a reference only when a topic phrase and a distinguishing feature both match."""
    q = normalize(question)
    sources = list(balance_source_ids(q))
    if re.search(TRACER_WINDOW_CONDITIONS,q):
        sources.append('R-TRACERWINDOW')
    if re.search(COVERAGE_SLOPE_CONDITIONS,q):
        sources.append('R-COVERAGESLOPE')
    if ('间歇' in q and '平衡' in q and '一级' in q
            and re.search(r'⇌|↔|⇄|<=>',q) and re.search(r'恒温|等温',q) and '恒容' in q
            and not re.search(r'非恒|非等温|半间歇|零级|二级|副反应|补料',q)):
        sources.append('R-FLOW')
    if ('非等温' in q and re.search(r'全混釜|单釜',q)
            and re.search(r'线性化|特征值|雅可比|行列式',q)
            and re.search(r'动态|稳定性|小扰动',q)):
        sources.append('R-STABILITY')
    if ('层流' in q and re.search(r'停留时间|e\(t\)|f\(t\)',q)
            and re.search(r'圆管|速度分布|通量|抛物线|充分发展',q)):
        sources.append('R-LAMINAR')
    if ('半衰期' in q and '恒容' in q and re.search(r'恒温|等温',q)
            and re.search(r'趋势线|回归|拟合|级数',q)
            and not re.search(r'非恒温|非恒容|非等温|多元|变容|换热',q)):
        sources.append('V2.1-14')
    if (re.search(BATCH_PRESSURE_CONDITIONS,q) and re.search(r'动力学|速率|随时间',q)
            and ('半衰期' not in q or '随时间' in q)):
        sources.append('R-BATCHPRESSURE')
    if ('间歇' in q and re.search(r'不等摩尔|两反应物|双反应物|a\s*\+\s*b',q)
            and re.search(r'拟合|线性|趋势线',q)):
        sources.append('R-TWOREACTANTFIT')
    if ('全混釜' in q and re.search(r'回流|循环',q) and '新鲜' in q
            and re.search(r'生成速率|产量|转化率',q)):
        sources.append('R-CSTRRECYCLE')
    if ('气膜' in q and '液膜' in q and re.search(r'亨利|阻力|吸收|推动力',q)):
        sources.append('R-FILMRESISTANCE')
    if ('表面反应' in q and '吸附' in q and re.search(r'脱附[^。]{0,10}平衡',q)
            and re.search(r'覆盖度|稳态|位点|速率式|动力学',q)):
        sources.append('R-SURFACESTEADY')
    if (re.search(r'全混釜|全混流',q) and re.search(r'平推|柱塞',q)
            and re.search(r'(?:消耗速率|逆速率|耗率).{0,5}随(?:着)?(?:转化率|x)|单调性',q)
            and re.search(r'体积|容积',q)):
        sources.append('R-RATECOMPARISON')
    if '全混釜' in q and '隐式求导' in q and re.search(r'体积|容积|dc/dv',q):
        sources.append('R-CSTRDERIVATIVE')
    if ('理想气体' in q and '摩尔流量' in q and '转化率' in q
            and re.search(r'出口.{0,12}摩尔分(?:数|率)|分母',q)):
        sources.append('R-GASFRACTION')
    if (re.search(r'等容|等体积|等容积',q) and '串联' in q and re.search(r'全混|多釜|串釜',q)
            and re.search(r'求.{0,18}(?:体积|容积)|所需.{0,10}(?:体积|容积)|反推',q)
            and not re.search(r'非等温|回流|有加料|两釜分配|不等容|体积不等',q)):
        sources.append('R-EQUALDESIGN')
    if (re.search(r'全混',q) and '出口浓度' in q and re.search(r'拟合|趋势线|回归|幂律',q)
            and re.search(r'动力学|稳态|流量|实验',q)):
        sources.append('M13')
    local_gas = ('理想气体' in q and '体积流量' in q and '浓度' in q
                 and re.search(r'比值|相对|浓度比',q) and re.search(r'温度|t\s*/\s*t_?0',q)
                 and re.search(r'压力|p\s*/\s*p_?0',q))
    if local_gas:
        sources.append('R-GASREACTOR')
    if (re.search(r'理想气体|气相',q) and re.search(r'恒温|等温|温度比|t\s*/\s*t_?0',q)
            and re.search(r'平推|全混|体积流量比|q\s*/\s*q_?0',q)
            and re.search(r'平衡|分压|浓度比|变容|膨胀|收缩|容积|体积|速率|体积流量比|q\s*/\s*q_?0',q)
            and not re.search(r'轴向扩散|绝热|换热|图表|像素',q)):
        sources.append('R-GASREACTOR')
    if re.search(r'平行|并行',q) and re.search(r'选择性|收率|目标支路|副反应级数|选型',q):
        sources.append('R-PARALLEL')
    if (re.search(r'连串|串联反应|a\s*(?:→|->)\s*p\s*(?:→|->)\s*s',q)
            and re.search(r'峰值|峰后|最高|最大|中间产物|瞬时与累计',q)):
        sources.append('R-SERIES')
    if (re.search(r'非等温|热量衡算|能量衡算|物料衡算|换热|多稳态|介质恒温',q)
            and re.search(r'平推|全混釜|单釜|稳态',q)
            and re.search(r'热量|温度|热容|换热|耦合|冷却|稳态根',q)):
        sources.append('R-COUPLED')
    if (re.search(r'速率表|表列速率|原速率|倒数|消耗速率',q)
            and re.search(r'插值|端点|梯形|表内|解析积分',q)):
        sources.append('R-TABLE')
    if re.search(r'读图|查图|图表|坐标|轴标|像素',q) and re.search(r'曲线|对数|剩余分率|转化率|读数',q):
        sources.append('R-CHART')
    if (re.search(r'外膜|外扩散', q) and '内扩散' in q
            and re.search(r'流速|气速|粒径|颗粒大小|区分|排查', q)):
        sources.append('R-DIFFUSION')
    if re.search(r'轴向扩散|轴向弥散|丹克沃茨|danckwerts|一维扩散', q):
        sources.append('R-BOUNDARY')
        if '方差' in q and '闭式' in q and '开式' not in q:
            sources.append('V4.2-25')
    if (re.search(r'脉冲|阶跃', q) and re.search(r'停留时间|示踪|累计|基线|e\(t\)|f\(t\)', q)):
        sources.append('R-RTD')

    if (re.search(r'停留时间(?:密度|分布)|累计分布|[ef]\(θ\)|示踪', q)
            and re.search(r'平推|柱塞', q) and '全混' in q):
        sources.append('095')
    if (re.search(r'膨胀|摩尔膨胀|变容|浓度比', q)
            and re.search(r'气相|气体|恒压|摩尔数|分压|惰性', q)):
        sources.append('R-GAS')
    if (re.search(r'球形|圆柱|等效球|平板|直径|半径', q)
            and re.search(r'有效因子|thiele|内扩散|模数|特征长', q)):
        sources.append('R-SHAPE')
    if re.search(r'临界.*流化|流化.*临界', q) and re.search(r'压降|u_?mf|空塔|床重|速度|气速', q):
        sources.append('V9.2-08')
    elif re.search(r'固定床|床层', q) and re.search(r'压降|流阻|ergun', q):
        sources.extend(('V9.1-10','171'))
    if re.search(r'固定床|催化床', q) and re.search(r'装填|填充|堆积|速率基准|每克|骨架', q):
        sources.append('R-RATEBASIS')
    if ('绝热' in q and re.search(r'刚性|密闭|恒容|间歇|焓|内能|热容', q)):
        sources.append('R-HEAT')
    if re.search(r'全混釜|平推流|柱塞流|间歇|批式', q) and re.search(r'容积|体积|空时|反应时间|沿程', q):
        if not re.search(r'非等温|绝热|变密度|轴向扩散|变容|回流|催化剂', q):
            sources.append('R-FLOW')
    if 'bet' in q and re.search(r'线性|斜率|截距|比表面|单层', q):
        sources.append('V6.1-09')
    if 'arrhenius' in q and re.search(r'回归|趋势线|斜率|截距|横轴|纵轴', q):
        sources.append('M11')
    return list(dict.fromkeys(sources))


def verified_formula(question):
    q = normalize(question)
    quantified = re.search(r'=\s*[+-]?(?:\d|\.\d)|\d+(?:\.\d+)?\s*(?:%|min|mol|kpa|°c|毫米)',q)
    if not quantified and not re.search(r'非等温|变物性|压降|两台|多台|回流|再循环|反应器串联',q):
        topics = topic_sources(question)
        single_gas = ('理想气体' in q and re.search(r'恒温|等温',q) and re.search(r'恒压|等压',q)
                      and re.search(r'只有.*反应|单一反应|单反应',q)
                      and not re.search(r'多反应|副反应|液相|绝热|换热',q))
        if 'R-GASREACTOR' in topics and single_gas:
            if re.search(r'推导.*浓度比|浓度比.*公式',q):
                return 'R-GASREACTOR'
            if all(w in q for w in ('可逆','平衡转化率','一级','无入口')) and re.search(r'a\s*(?:⇌|↔)\s*p',q):
                return 'R-GASREACTOR'
        if ('R-PARALLEL' in topics and all(w in q for w in ('两条','一对一','不可逆','转化率','全混','平推'))
                and re.search(r'恒温|等温',q) and re.search(r'恒体积流量|恒密度|恒容',q)
                and re.search(r'相同转化率|同一转化率',q)
                and re.search(r'目标.{0,14}级数|选择性.{0,12}比较',q)
                and not re.search(r'变体积|变容|变密度|串联|加料|其他组分',q)):
            return 'R-PARALLEL'
        if ('R-SERIES' in topics and all(w in q for w in ('一级','不可逆'))
                and re.search(r'恒温|等温',q) and re.search(r'恒容|恒体积流量|恒密度',q)
                and re.search(r'(?:初始|进料|入口).{0,3}(?:只有|仅含|只含)\s*a|入口无\s*p',q)
                and re.search(r'相等|峰值|峰后|累计选择性',q)
                and not re.search(r'变体积|变密度|变容|非一级|有初始产物|初始已有',q)):
            return 'R-SERIES'
    if ('R-CHART' in topic_sources(question)
            and re.search(r'没有图|没有原图|没给图|未提供图|未给.*曲线|无曲线数据|没看见图',q)
            and re.search(r'能否|能不能|是否可以|怎么读|缺什么',q)
            and not re.search(r'\by\s*=|插入.*数据|图见附',q)):
        return 'R-CHART'
    if (all(term in q for term in ('绝热', '间歇', '初始'))
            and ('刚性' in q or '恒容' in q)
            and re.search(r'能(?:否|不能)?唯一|是否能够唯一|能否求', q)
            and re.search(r'(?:c[_ ]?p\s*[,，_]\s*s|s\s*(?:的)?热容).{0,12}(?:未给|未知|缺少)', q)
            and not re.search(r'(?:合计|总|总和|两产物).{0,10}(?:热容|比热)|k\s*(?:恒定|不变)|速率常数不随温度', q)):
        return 'M12'
    if (not quantified and all(term in q for term in ('稳态', '不可逆', '全混釜', '平推流', '转化率'))
            and re.search(r'等温|恒温|同温恒密度', q)
            and ('恒容' in q or '恒密度' in q) and ('正一级' in q or '一级' in q or '正级数' in q)
            and re.search(r'哪个体积更大|哪个容积更大|比较.{0,18}(?:体积|容积)|体积.*大小|容积.*大小', q)
            and re.search(r'相同|一致', q)
            and not re.search(r'非等温|不同温|非恒|自催化|并联|串联|一级与|不同的目标|计算.*数值', q)):
        return 'V3.3-05'
    if ('R-BOUNDARY' in topic_sources(question) and all(w in q for w in ('开式','闭式','边界'))
            and re.search(r'两个|分别|怎么写|能.*单一|未说明|没有说|未指明|区别',q)
            and not re.search(r'(?:pe|da)\s*=',q)):
        return 'R-BOUNDARY'
    if ('R-SHAPE' in topic_sources(question) and '主体浓度' in q and '表面浓度' in q
            and re.search(r'未排除.*外膜|外膜.*仍|还存在.*外膜|外膜.*明显',q)
            and re.search(r'能否|能不能|可以|适用',q)
            and not re.search(r'计算.*(?:数值|结果)|\d+\s*(?:mol|m/s)',q)):
        return 'R-SHAPE'
    if (not quantified and all(w in q for w in ('零级','全混釜','平推流','等温','不可逆','转化率'))
            and re.search(r'等密度|恒密度|恒容',q) and re.search(r'相等|体积.*大小|比较.*容积',q)
            and re.search(r'同一|相同',q) and re.search(r'尚未耗尽|未耗尽|未达到完全转化',q)
            and not re.search(r'非等温|不相同|串联|有回流|变化为',q)):
        return 'R-FLOW'
    if re.search(r'计算.*(?:结果|数值)|取值|若改|变为|比较|推导|例题|举例|给定|同时求|并求|为什么|原因', q):
        return ''
    is_numeric = bool(re.search(r'[=＝]\s*[+-]?\d|\d+(?:\.\d+)?\s*(?:%|min|mol|kpa|°c|毫米)', q))
    if not is_numeric and 'R-DIFFUSION' in topic_sources(question) and re.search(r'辨别|区分|排查|检验|判断', q):
        return 'R-DIFFUSION'
    if (not is_numeric and 'R-RTD' in topic_sources(question)
            and re.search(r'未回到|没回到|未到平台|没到平台|截尾',q)
            and re.search(r'能否|可以.*吗|能不能|是否',q)):
        return 'R-RTD'
    if ('闭式' in q and '轴向扩散' in q and '方差' in q
            and re.search(r'公式|关系式|关系方程', q)
            and not re.search(r'不为零|非零|开式|脉冲.*数据|阶跃.*数据', q)):
        return 'V4.2-25'
    if (('excel' in q or '趋势线' in q) and 'arrhenius' in q
            and re.search(r'横轴|纵轴|截距|画什么图', q)
            and not re.search(r'(?:斜率|截距)\s*(?:=|为|是)?\s*[+\-−.0-9]|'
                              r'(?<![a-z0-9_])[mby]\s*=\s*[+\-−.0-9]',q)):
        return 'M11'
    return ''


class Library:
    def __init__(self):
        entries = json.loads((ROOT / '知识库.json').read_text(encoding='utf-8'))
        for entry in entries:
            entry['kind'] = 'handbook'
        methods = (ROOT / METHOD_REF).read_text(encoding='utf-8')
        for i, section in enumerate(methods.split('\n## ')[1:], 1):
            title, body = section.split('\n', 1)
            entries.append({'id': f'M{i}', 'path': title, 'ref': METHOD_REF,
                            'text': body.strip(), 'kind': 'method'})
        for name in ('课件与教师答案.json', '校核资料.json', '课后答案参考.json'):
            extra = ROOT / name
            if extra.is_file():
                entries.extend(json.loads(extra.read_text(encoding='utf-8')))
        self.by_id = {entry['id']: entry for entry in entries}
        # Verified transcription can replace an older, incomplete handbook entry.
        self.entries = list(self.by_id.values())
        self.by_exercise = {entry['exercise']: entry for entry in self.entries if 'exercise' in entry}
        self.counts = Counter(entry['kind'] for entry in self.entries)
        self.posting = defaultdict(list)
        self.index_documents()

    def index_documents(self):
        indexed = []
        for entry in self.entries:
            title = Counter(terms(entry['path'] + ' ' + entry.get('keywords', '')))
            body_text = entry['text']
            if entry['kind'] == 'slide':
                body_text = body_text.split('〔图片的文字识别', 1)[0]
            if '固定床 流阻与传递' in entry['path'] and '150' in body_text and '1.75' in body_text:
                body_text += ' Ergun 固定床床层压降'
            body = Counter(terms(body_text))
            indexed.append((title, body))
        lengths = [sum(body.values()) for _, body in indexed]
        avg = sum(lengths) / len(lengths)
        for i, ((title, body), length) in enumerate(zip(indexed, lengths)):
            scale = 1.1 * (0.63 + 0.37 * length / avg)
            for token in title.keys() | body.keys():
                weight = body[token] + 2.8 * min(title[token], 1)
                self.posting[token].append((i, 2.1*weight/(weight+scale)))
        count = len(self.entries)
        self.idf = {token: math.log1p((count-len(rows)+0.5)/(len(rows)+0.5))
                    for token, rows in self.posting.items()}

    def search(self, question, kinds=None):
        exercise=attachment_key(question)
        if exercise:
            entry=self.by_exercise.get(exercise)
            return [entry] if entry and (kinds is None or entry['kind'] in kinds) else []
        scores = defaultdict(float)
        for word in sorted(set(terms(question))):
            hits = self.posting.get(word)
            if not hits:
                continue
            idf = self.idf[word] * (0.38 if word.startswith('=') else 1)
            for i, weight in hits:
                scores[i] += idf * weight
        candidates = []
        for i, score in scores.items():
            entry = self.entries[i]
            kind = entry['kind']
            if kinds is None or kind in kinds:
                weight = KIND_WEIGHT.get(kind, 1)
                if kind == 'teacher' and any(k in question for k in ('老师', '作业', '手写', '参考答案')):
                    weight *= 1.22
                candidates.append((score*weight, entry))
        ranked = [entry for _, entry in sorted(candidates, key=lambda row: (-row[0], row[1]['id']))]
        priority = [self.by_id[key] for key in topic_sources(question) if key in self.by_id
                    and (kinds is None or self.by_id[key]['kind'] in kinds)]
        seen = {entry['id'] for entry in priority}
        ranked = [*priority, *(entry for entry in ranked if entry['id'] not in seen)]
        identity = normalize_id(question)
        if identity in self.by_id:
            exact = self.by_id[identity]
            if kinds is None or exact['kind'] in kinds:
                return [exact, *(entry for entry in ranked if entry['id'] != identity)]
        return ranked

    def lookup(self, query, category):
        kinds = {'teacher'} if category == 'teacher' else {'slide', 'slide_verified', 'verified_rule'}
        key = teacher_key(query) if category == 'teacher' else normalize_id(query)
        match = self.by_id.get(key)
        if match and match['kind'] in kinds:
            if match['kind'] == 'slide':
                related = [entry for entry in self.entries if entry['kind'] == 'slide_verified'
                           and entry['source_file'] == match['source_file'] and match['pages'][0] in entry['pages']]
                return [*related, match] if related else [match]
            return [match]
        if not query:
            return [entry for entry in self.entries if entry['kind'] in kinds]
        return self.search(query, kinds)[:4]


def entry_context(entry):
    if entry['kind'] == 'slide':
        return entry['context']
    if entry['id'] in ('R-FILMRESISTANCE','R-TWOREACTANTFIT'):
        return entry['text'].split('本题',1)[0]
    return entry['text']


def reaction_evidence(results, question):
    """For a specified ideal reactor, expose its governing balance and leave other models out."""
    q=normalize(question)
    balance_ids = balance_source_ids(q)
    if balance_ids:
        scoped = [e for entry_id in balance_ids for e in results if e['id']==entry_id]
        if scoped:
            return scoped
    if not re.search(r'另求|同时求|还求|顺便|附加问', q):
        for conditions, keys in PHOTO_CONTEXT:
            if all(re.search(condition, q) for condition in conditions):
                scoped = [entry for key in keys for entry in results if entry['id'] == key]
                if scoped:
                    return scoped
    if re.search(TRACER_WINDOW_CONDITIONS,q) and not re.search(r'方差|平均停留时间|转化率|反应器体积|实验数据',q):
        basis = next((entry for entry in results if entry['id']=='R-TRACERWINDOW'),None)
        if basis:
            return [basis]
    if re.search(COVERAGE_SLOPE_CONDITIONS,q) and not re.search(r'拟合|趋势线|控速步|三种机理|求.*覆盖率',q):
        basis = next((entry for entry in results if entry['id']=='R-COVERAGESLOPE'),None)
        if basis:
            return [basis]
    if (all(term in q for term in ('自催化','逆速率','串联','全混'))
            and re.search(r'平推管|平推流|\bpfr\b',q)
            and not re.search(r'非等温|不同温度|变密度|变流量|回流|并联|级间(?:补加|抽出)',q)):
        rule = next((entry for entry in results if entry['id']=='R-RATECOMPARISON'),None)
        if rule:
            return [dict(rule,text=rule['text'].split('原创例',1)[0].strip())]
    if ('半衰期' in q and '恒容' in q and re.search(r'恒温|等温',q)
            and re.search(r'趋势线|回归|拟合|级数',q)
            and not re.search(r'非恒温|非恒容|非等温|变容|多元|随时间|换热',q)):
        basis = next((entry for entry in results if entry['id']=='V2.1-14'),None)
        if basis:
            return [basis]
    if ('孔容' in q and '球形' in q and '有效因子' in q and re.search(r'knudsen|克努森',q)
            and re.search(r'等温|恒温',q) and '一级' in q
            and not re.search(r'非等温|非一级|非球形|忽略外膜.*不成立|外膜不可忽略|壁温',q)):
        ids = ('R-SHAPE','155')
        scoped = [entry for entry_id in ids for entry in results if entry['id']==entry_id]
        if scoped:
            return scoped
    if ('理想气体' in q and '活化能' in q and re.search(r'浓度(?:基准|速率式|式)',q)
            and re.search(r'分压|p_[a-z]',q) and not re.search(r'回归|逸度|非理想|反应器比较',q)):
        basis = next((e for e in results if e['id']=='V2.1-05'),None)
        if basis:
            return [basis]
    if ('均相' in q and '基元' in q and '速率' in q
            and not re.search(r'非均相|气固|气液|固液|吸附|脱附|位点|分压|表面',q)):
        basis = next((e for e in results if e['id']=='060'),None)
        if basis:
            return [basis]
    if (all(term in q for term in ('气液','液膜','界面','主体'))
            and re.search(r'液含率|总(?:反应器)?体积',q)
            and re.search(r'忽略气膜|气膜(?:阻力)?可忽略',q)
            and not re.search(r'不(?:可|能)?忽略气膜|气膜(?:阻力)?不可忽略|颗粒|气液固',q)):
        basis = next((entry for entry in results if entry['id']=='R-FILMRESISTANCE'),None)
        if basis:
            return [basis]
    film_context = re.sub(r'(?:无|没有|不发生|不考虑)(?:液相)?化学反应','',q)
    if (re.search(r'亨利|双膜|两膜',q) and re.search(r'膜阻力|气膜.*液膜|液膜.*气膜',q)
            and not re.search(r'化学反应|瞬时反应|反应面|反应增强|扩散系数|膜厚|传质面积|温度变化',film_context)):
        basis = next((e for e in results if e['id']=='R-FILMRESISTANCE'),None)
        if basis:
            return [basis]
    if (re.search(r'脉冲.*示踪|示踪.*脉冲',q) and re.search(r'线性插值|分段线性|连成线段',q)
            and re.search(r'\bt\s*/\s*(?:min|s|h|分钟|秒|小时)\b',q)):
        ids = ('R-RTD','R-FLOW') if re.search(r'一级|转化率',q) else ('R-RTD',)
        scoped = [e for entry_id in ids for e in results if e['id']==entry_id]
        if scoped:
            return scoped
    reversible = re.search(r'(?<![a-z\d+])([a-z])\s*(?:⇌|↔|⇄|<=>)\s*([a-z])(?![a-z\d]|\s*\+)',q)
    if (reversible and reversible[1]!=reversible[2] and '间歇' in q and '恒容' in q and '平衡' in q
            and not re.search(r'[\d+]\s*$',q[:reversible.start()])
            and len(re.findall(r'⇌|↔|⇄|<=>|→|->',q))==1
            and re.search(r'恒温|等温',q) and '一级' in q
            and not re.search(r'非恒|非等温|非一级|半间歇|零级|二级|副反应|补料|回流',q)):
        rule = next((e for e in results if e['id']=='R-FLOW'),None)
        if rule:
            a,p = (species.upper() for species in reversible.groups())
            text = (f'封闭、恒温恒容、单一一对一正逆一级反应。组分衡算为 '
                    f'−dC_{a}/dt=k_f C_{a}−k_r C_{p}；两组分浓度之和恒定。'
                    '净速率在平衡点为零。偏离平衡量按 exp[−(k_f+k_r)t] 衰减，时标由正逆常数之和确定。')
            return [dict(rule,text=text)]
    if ('惰性示踪' in q and '理想平推流' in q and '理想全混' in q and '出口' in q
            and re.search(r'阶跃|持续(?:以|按)',q) and not re.search(r'串联|并联|非理想|曲线',q)):
        ids = ('095','R-FLOW')
        scoped = [e for entry_id in ids for e in results if e['id']==entry_id]
        if scoped:
            return scoped
    if ('间歇' in q and '恒容' in q and re.search(r'不等摩尔|等计量|双反应物',q)
            and re.search(r'线性化|趋势线|一元线性',q)
            and not re.search(r'回流|非恒容|多元|分压|吸附|变温',q)):
        rule = next((e for e in results if e['id']=='R-TWOREACTANTFIT'),None)
        if rule:
            return [rule]
    if ('全混' in q and '稳态' in q and re.search(r'停机|故障|切断',q)
            and re.search(r'进料',q) and re.search(r'出料|出液',q)
            and re.search(r'等温|恒温',q) and re.search(r'等密度|恒密度|恒容',q)
            and not re.search(r'非等温|非恒容|变容|变密度',q)):
        rule = next((e for e in results if e['id']=='R-FLOW'),None)
        if rule:
            return [rule]
    series_path = re.search(r'(?<![a-z\d+])a\s*(?:→|->)\s*([a-z])\s*(?:→|->)\s*([a-z])(?![a-z\d+])',q)
    if (series_path and len(set(('a',*series_path.groups())))==3 and '串联' in q and '全混' in q
            and '不可逆' in q and '一级' in q and '稳态' in q and re.search(r'恒温|等温',q)
            and re.search(r'恒密度|等密度|恒体积流量',q)
            and not re.search(r'非等温|不恒定|非一级|非稳态|回流|并联|其他反应',q)):
        rule = next((e for e in results if e['id']=='R-SERIES'),None)
        if rule:
            middle = series_path[1].upper()
            text = (f'稳态、等温、恒流，各釜空时 τ_j=V_j/Q，以 j−1 的出口作为第 j 釜入口。'
                    f'各釜用出口速率，C_A,j=C_A,j−1/(1+k₁τ_j)，'
                    f'C_{middle},j=(C_{middle},j−1+τ_j k₁ C_A,j)/(1+k₂τ_j)。'
                    f'后级的 {middle} 物料衡算含上游带入项，各级的生成与消耗均按本级出口组成。')
            return [dict(rule,text=text)]
    if ('平行反应' in q and '不可逆' in q and '一对一' in q and '平推流' in q and '全混' in q
            and re.search(r'出口.{0,8}(?:浓度|c_[a-z])|产物分率',q)
            and re.search(r'恒体积流量|恒密度|等密度',q) and not re.search(r'非恒|非等温|回流|变温',q)):
        rule = next((e for e in results if e['id']=='R-PARALLEL'),None)
        if rule:
            return [rule]
    if re.search(r'非等温|变物性|变密度|回流|多釜|串联釜|示踪|e\(t\)|热量|放热|夹套|多相|二级连串',q):
        return None
    if not re.search(r'等温|恒温',q):
        return None
    cstr='全混' in q or '单釜' in q
    along=bool(re.search(r'间歇|平推|柱塞',q))
    arrow=r'\s*(?:→|->)\s*'
    scheme=re.search(r'(?<![a-z0-9+])a'+arrow+r'([a-z])'+arrow+r'([a-z])(?![a-z0-9+])',q)
    if (scheme and len({'a',*scheme.groups()})==3 and re.search(r'不可逆',q) and '一级' in q
            and re.search(r'恒密度|等密度|恒体积流量|恒容',q) and (cstr or along)
            and re.search(r'入口无|进料无|(?:进料|初始|入口)(?:中)?\s*(?:只有|只含|仅含)|纯\s*a|只有\s*a\s*进料',q)):
        rule=next((e for e in results if e['id']=='R-SERIES'),None)
        if not rule:
            return None
        if cstr and along:
            return [rule]
        mid=scheme[1].upper()
        if cstr:
            text=(f'以 C₀ 为 A 进料浓度，入口无 {mid}。稳态、等温、恒体积流量的单台全混釜按出口速率列式：'
                  f'C₀−C_A=τk₁C_A，C_{mid}=τ(k₁C_A−k₂C_{mid})。因此 '
                  f'C_{mid}/C₀=k₁τ/[(1+k₁τ)(1+k₂τ)]。求峰值时设对 τ 的导数为零，'
                  '导数的符号是 1−k₁k₂τ² 的符号。k₁=k₂=k 时令 z=kτ，f=z/(1+z)²，'
                  '由 (1+z)²−4z=(1−z)²≥0 得 f≤1/4，等号条件 z=1。求给定空时的浓度须分别代入各工况。')
            label='单台全混釜专用推导'
        else:
            text=(f'等温不可逆一级连串，初始只有 A。恒容间歇或恒流平推以时间或空时 s 为自变量。'
                  f'dC_A/ds=−k₁C_A，dC_{mid}/ds=k₁C_A−k₂C_{mid}。解为 '
                  f'C_{mid}/C₀=k₁[exp(−k₁s)−exp(−k₂s)]/(k₂−k₁)。'
                  '若 k₁=k₂=k，则 f=ks exp(−ks)，最高点 s=1/k，f_max=1/e。'
                  '峰后瞬时净生成率为负，累计生成量在有限正时间仍为正。')
            label='恒容间歇或平推流推导'
        return [dict(rule,path=rule['path']+' · '+label,text=text)]
    if ('平行' in q and '一对一' in q and re.search(r'选择性|累计分率',q)
            and re.search(r'恒密度|等密度|恒体积流量|恒容',q) and (cstr or along)):
        rule=next((e for e in results if e['id']=='R-PARALLEL'),None)
        if rule:
            text=(rule['text']+' 若 φ 随转化率递增，则每一点都有 φ(z)≤φ(X)。从 0 到 X 积分再除以 X，'
                  '可得沿程平均≤出口值；递减时不等号反向。固定进料下所需平推体积 '
                  'V=F_A0∫dX/Σr_i，各支路速率同时改变时分别检查局部分率和总耗率。')
            return [dict(rule,text=text)]
    return None


def select_context(results, concise, question=""):
    scoped=reaction_evidence(results,question)
    if scoped:
        return scoped
    slots = 2 if concise else 3
    budget = 820 if concise else 1540
    chosen = []
    used = set()
    relevant = set(terms(question))
    covered = set()
    example_intent = bool(re.search(r'原题|参考答案|老师答案|例题|例[一二三四五0-9]', question))
    question_text = normalize(question)
    preferred = [entry for entry in results
                 if example_intent or (entry['kind'] != 'teacher'
                                       and not (entry['kind']=='handbook' and '作业题解' in entry['path']))]
    preferred = [entry for entry in preferred
                 if entry['id'] not in PROOF_SOURCE_CONDITIONS
                 or re.search(PROOF_SOURCE_CONDITIONS[entry['id']],question_text)]
    if ('流化床' in question_text and re.search(r'床高|稀相|浓相|床膨胀',question_text)
            and not re.search(r'摩尔膨胀|化学膨胀|计量系数|摩尔数变化|变容反应',question_text)):
        preferred = [e for e in preferred if e['id'] not in ('R-GAS','R-GASREACTOR')]
    phase_transfer = ('亨利' in question_text and '吸收' in question_text) or (
        '气液' in question_text and '界面' in question_text and re.search(r'气膜|液膜',question_text)
    )
    if phase_transfer and not re.search(r'理想气体|体积流量|气相化学反应',question_text):
        preferred = [e for e in preferred if e['id'] not in ('V2.1-05','R-GAS','R-GASREACTOR')]
    if not re.search(r'bet|吸附|单层',question_text):
        preferred = [e for e in preferred if e['id']!='V6.1-09']
    if not ('全混' in question_text and re.search(r'平推流|平推管|柱塞',question_text)):
        preferred = [e for e in preferred if e['id']!='V3.3-05']
    if preferred and preferred[0]['id']=='M13' and not re.search(r'arrhenius|不同温度|传质|吸附|并比较',question_text):
        return preferred[:1]
    if (preferred and preferred[0]['id']=='M11'
            and all(word in question_text for word in ('活化能','指前因子'))
            and re.search(r'log\s*10|(?<![\d.])\d{2,}\s*/\s*t\b',question_text)
            and not re.search(r'另求|再求|同时求|还求|活塞流|平推|全混',question_text)):
        return preferred[:1]
    if (preferred and preferred[0]['id']=='R-GASREACTOR' and '体积流量' in question_text and '浓度' in question_text
            and re.search(r'比值|相对|浓度比',question_text)
            and not re.search(r'容积|体积设计|长度|热量|换热|速率常数|压降方程',question_text)):
        return [e for e in preferred if e['id'] in ('R-GASREACTOR','R-GAS')][:slots]
    if (('零级' in question_text and '正级数' not in question_text)
            or (preferred and preferred[0]['id']=='R-RATECOMPARISON')):
        preferred = [entry for entry in preferred if entry['id'] != 'V3.3-05']
    for entry in preferred:
        body = entry_context(entry)
        if not body or entry['path'] in used:
            continue
        if chosen and entry['kind'] == 'slide' and any(other['kind'] != 'slide' for other in chosen):
            continue
        if chosen and len(body) > budget:
            continue
        matched = relevant.intersection(terms(entry['path'] + ' ' + body))
        if (concise and chosen and chosen[0]['kind'] in ('slide_verified', 'method', 'verified_rule')
                and len(matched - covered) < 2):
            continue
        covered.update(matched)
        chosen.append(entry)
        used.add(entry['path'])
        budget -= len(body)
        if (concise and entry['kind'] in ('slide_verified', 'method', 'verified_rule')
                and re.search(r'只(?:给|写|要)|未给|能唯一|给出[^。？！]*公式', question)):
            break
        if len(chosen) == slots:
            break
    return chosen


def print_entries(results, summary=False):
    if not results:
        print('没有找到匹配资料。可试试题号、课件编号或“脉冲示踪”“有效因子”等术语。')
    for entry in results:
        source = entry['ref'] or HANDBOOK
        print(f'\n[{entry["id"]}] {entry["path"]}\n出处  {source}')
        if not summary:
            print(entry['text'])
