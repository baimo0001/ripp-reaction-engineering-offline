"""Course fill-ins, short answers, and checked past-exam balances."""
import math
import re

from 数值工具 import NUMBER, normalize_numeric_text
from 确定性求解 import sphere


BLANK = re.compile(r'(?:\\?_){2,}|[□▢]+|\[[ \t]*\]|(?<![a-z0-9_])\([ \t]*\)')
NUMBERED_FILL = re.compile(r'^[ \t]*(?:\((\d+)\)|(\d+)[.、](?!\d))[ \t]*',re.M)
CHOICE = re.compile(r'选择题|单选|多选|选出正确|从以下|判断正误|(?:^|\n)[ \t]*[a-d][.、)](?!\d)')
SHORT_REQUEST = re.compile(r'简答|简述|概述|简要(?:说明|回答|比较|阐述|解释)|试述|'
                           r'^\s*(?:请)?(?:解释|为什么)|写出.{0,35}宏观动力学.{0,8}步骤|'
                           r'^\s*(?:请)?比较.{0,80}(?:流动特征|本质差异)|'
                           r'反应器.{0,12}(?:有哪些|有什么).{0,15}(?:优点|缺点)|'
                           r'分段.{0,35}(?:应满足|需满足).{0,10}极值条件')


def question_style(question):
    q = normalize_numeric_text(question)
    fill = '填空' in q or bool(BLANK.search(q))
    short = bool(SHORT_REQUEST.search(q))
    if (CHOICE.search(q) or '计算题' in q or '证明题' in q or
            (fill and short) or q.startswith(('为什么说填空','解释填空'))):
        return None
    if fill:
        return 'fill'
    if short and not re.search(r'求出.{0,15}(?:数值|体积|反应时间)|算出|计算.{0,8}(?:数值|装量|转化率)|请证明',q):
        return 'short'
    return None


FILL_APPLICATIONS = (
    ((r'两股',r'全混',r'混合浓度',r'总流量'),
     '(q₁C₁+q₂C₂)/(q₁+q₂)','R-FLOW'),
    ((r'平行支路',r'等进料示踪浓度|相同入口示踪',r'权重'),
     '该支路的体积流量份额 q_i/Σq_j','R-RTD'),
    ((r'(?:只|仅)进不出',r'恒密度',r'入(?:料|口).{0,6}不含\s*a',r'a\s*不反应|a\s*不参与反应',r'dc_?a/dt'),
     '−q C_A/V','057'),
    ((r'平行支路|并联支路',r'混合方差',r'按流量混合',r'各支路均值相对于',r'偏差平方'),
     '总体平均停留时间','R-RTD'),
    ((r'理想气体',r'单一可逆',r'总计量数相等|δν_?g\s*=\s*0',r'温度和入口组成固定',
      r'提高总压|总压增加',r'平衡转化率'),
     '不变','R-GAS'),
    ((r'等温恒密度|恒温恒密度',r'不可逆',r'-r_?a\s*=\s*k\s*/\s*c_?a',
      r'同进料',r'同正转化率|相同正转化率',r'单台\s*cstr|单台全混',r'pfr|平推',r'体积'),
     '小','R-RATECOMPARISON'),
    ((r'固定组成',r'放热可逆',r'内点',r'速率最大',r'正向速率与逆向速率之比',r'活化能'),
     'E_r/E_f','V5.1-17'),
    ((r'闭式轴向扩散',r'出口',r'轴向梯度'),
     '零（dC/dz=0）','V4.2-25'),
    ((r'恒密度',r'一级不可逆|不可逆一级',r'两台等容\s*cstr|两台等容全混',r'总空时',r'剩余分率'),
     '(1+kτ/2)⁻²','V4.2-16'),
    ((r'独立',r'串联',r'方差有限',r'方差'),
     '和','V4.1-10'),
    ((r'刚性',r'绝热',r'间歇',r'能量衡算',r'焓变'),
     '反应内能变 ΔU_r','R-HEAT'),
    ((r'单热容',r'局部渐近稳定',r'去热|移热',r'生热',r'斜率'),
     '大于','052'),
    ((r'外膜阻力',r'正净耗率',r'c_?as',r'c_?ab'),
     '低','R-DIFFUSION'),
    ((r'等温一级',r'球',r'半径减半',r'保持不变',r'thiele'),
     '1/2','V7.1-17'),
    ((r'一级球',r'φ\s*≫\s*1|φ\s*>>\s*1',r'主导|近似',r'半径'),
     '3/φ','V7.1-17'),
    ((r'分子吸附',r'同一种位点|同类位点',r'a\s*和惰性\s*i',r'空位分率',r'吸附方向'),
     '1+K_Ap_A+K_Ip_I','V6.1-05'),
    ((r'单组分',r'langmuir|朗缪尔',r'趋于无穷|→\s*∞',r'覆盖分率'),
     '1','V6.1-05'),
    ((r'等温一级',r'球',r'强粒内扩散',r'气膜忽略|忽略气膜',r'粒径减半',r'相同表面浓度'),
     '约 2 倍','V7.1-17'),
    ((r'外膜系数',r'颗粒有效',r'相同速率基准',r'串联',r'主体浓度'),
     '1/[1/k_f+1/(ηk_m)]','R-DIFFUSION'),
    ((r'每床层体积',r'堆积密度',r'按催化剂质量',r'r_?b'),
     'r_b/ρ_b','R-RATEBASIS'),
    ((r'ergun|厄贡',r'气速加倍',r'惯性压降',r'状态(?:、物性)?(?:不变|固定)'),
     '4','V9.1-10'),
    ((r'ergun|厄贡',r'黏度翻倍|粘度翻倍|黏度加倍',r'黏性|粘性',r'气速.{0,4}固定'),
     '2','V9.1-10'),
    ((r'恒截面',r'床层膨胀',r'固体持有量守恒',r'l\s*\(1\s*-\s*ε\)'),
     'L₀(1−ε₀)','V9.2-08'),
    ((r'stokes|斯托克斯',r'自由终端速度',r'与粒径',r'黏度固定|粘度固定'),
     '二','V9.2-08'),
    ((r'单颗粒',r'自由终端沉降',r'阻力',r'重力减去'),
     '浮力','V9.2-08'),
    ((r'亨利',r'p\s*=\s*h\s*c',r'分压为统一推动力',r'液膜阻力'),
     'H/k_L','R-FILMRESISTANCE'),
    ((r'两膜',r'液相化学反应',r'气速不变',r'不影响气相物性',r'气膜侧阻力'),
     '不变','R-FILMRESISTANCE'),
    ((r'恒移热固定床',r'内点温度极大',r'局部放热率',r'局部移热率',r'同一轴向单位'),
     '相等','R-EXAM-FLUX-TOPIC'),
    ((r'固定床',r'dt/dw\s*<\s*0',r'局部放热率',r'局部移热率'),
     '小于','R-EXAM-FLUX-TOPIC'),
)
FILL_INS = (
    (1, r'稳态.{0,20}(?:物料|组分)衡算.{0,20}(?:为零|等于零)',
     '积累项', '057'),
    (2, r'恒(?:温.{0,4}容|容.{0,4}温)|等温.{0,7}恒容', 't₁/₂=ln(2)/k', '062'),
    (2, r'(?:速率|生成率).{0,10}(?:化学计量|计量系数)|计量系数.{0,18}(?:速率|生成率)',
     '反应速率 r=r_i/ν_i', '060'),
    (3, r'全混.{0,40}取.{0,16}反应速率.{0,26}(?:平推流|pfr)|全混.{0,70}(?:平推流|pfr).{0,12}积分',
     ('出口状态', '沿程当地状态'), 'R-FLOW'),
    (3, r'(?:空速与空时|空时与空速).{0,8}(?:乘积|相乘)', '1', '070'),
    (4, r'(?:e\s*\(\s*t\s*\)|停留时间密度).{0,32}(?:量纲|单位)',
     '时间⁻¹', 'R-RTD'),
    (4, r'(?:脉冲|δ.{0,2}注入).{0,24}示踪.{0,30}(?:归一化|分母)',
     '扣除背景后的出口示踪浓度曲线总面积 ∫₀∞c(t)dt', 'R-RTD'),
    (5, r'平衡温度.{0,12}净(?:反应)?速率.{0,30}最(?:优|适)温度',
     ('为零', '最大'), '124'),
    (5, r'(?:刚性|恒容).{0,18}绝热.{0,18}间歇.{0,35}(?:热效应|反应热)',
     '反应内能变 ΔU_r', 'R-HEAT'),
    (6, r'langmuir|朗缪尔|朗谬尔', '空位覆盖分率 θ_*', 'V6.1-05'),
    (6, r'\bbet\b', '倒数，即 1/(斜率+截距)', 'V6.1-09'),
    (6, r'(?:快步|快速步骤).{0,30}(?:慢步|慢反应)|(?:慢步|慢反应).{0,30}(?:快步|快速步骤)',
     '准平衡', 'P6.1-13'),
    (7, r'(?:主体|主流).{0,18}颗粒.{0,12}(?:外表面|表面).{0,15}(?:传质|阻力)',
     '外膜传质阻力', 'R-DIFFUSION'),
    (7, r'(?:等温|恒温).{0,15}一级.{0,28}(?:有效因子|有效系数).{0,30}(?:上限|不超过|最多)',
     '1', 'V7.1-17'),
    (7, r'(?:thiele|蒂勒|梯勒|西勒).{0,25}(?:量纲|无量纲)',
     '无量纲', 'V7.1-17'),
    (7, r'(?:保留.{0,3}灰壳|缩核|未反应核).{0,32}(?:反应界面|反应面|界面位于)',
     '未反应核的外表面', 'R-ALBUM-SHRINKING'),
    (9, r'固定床.{0,30}(?:每(?:千)?克|每质量|单位催化剂质量|质量基准).{0,28}(?:床层体积|体积基准)',
     '催化剂堆积密度 ρ_b', 'R-RATEBASIS'),
    (9, r'(?:ergun|厄贡|厄根).{0,40}(?:黏性|粘性).{0,34}惯性',
     ('一', '二'), 'V9.1-10'),
    (9, r'(?:最小|临界|初始)流化.{0,30}(?:压降|压差).{0,25}(?:截面积|床截面|平衡)',
     '扣除流体浮力后的有效重力', 'V9.2-08'),
    (9, r'鼓泡.{0,42}(?:旁路|旁通)',
     '气泡相', '180'),
)


COURSE_FILLS = (
    ((r'三传一反',r'三传.{0,12}是指',r'一反.{0,10}是指'),
     ('动量传递','热量传递','质量传递','化学反应动力学'),'057'),
    ((r'恒容等温|等温恒容',r'平推流\s*/\s*全混流',r'三者.{0,15}一致',r'返混'),
     ('平推流（PFR）','空时','平均停留时间','反应时间','零'),'R-FLOW'),
    ((r'宏观流体|微观流体|最大混合度',r'尺度',r'混合程度',r'例外'),
     ('分子','等温一级不可逆（线性）','理想平推流（PFR）'),'054'),
    ((r'a\s*(?:→|->)\s*p',r'a\s*(?:→|->)\s*s',r'一级不可逆',r'目的产物\s*p',
      r'瞬间选择性\s*s_?p',r'与.{0,12}无关',r'函数'),
     ('k₁/k₂（以副产物速率为基准）','反应物浓度 C_A','温度 T'),'R-PARALLEL'),
    ((r'可逆放热',r'最优温度',r'平衡温度',r'大小关系',r'随着转化率|随转化率'),
     ('小于（<）','下降'),'V5.1-17'),
    ((r'外扩散',r'达姆克勒|\bd[a]?\s*=',r'等温一级',r'外扩散有效',r'消除.{0,6}判据|消除的判据'),
     ('k·c_g^(n−1)/(k_c a_m)','1/(1+Da)','Da<0.1'),'152'),
    ((r'球形',r'thiele|西勒|梯勒|蒂勒',r'严重内扩散',r'非等温放热',r'大于\s*1'),
     ('<1','>10','可能'),'V7.1-17'),
    ((r'孔径',r'平均自由程',r'孔壁',r'分子扩散',r'1/d\s*=',r'同时存在|综合扩散'),
     ('远小于分子平均自由程','努森（Knudsen）','1/D_AB+1/D_KA'),'R-PORECOMBINED'),
    ((r'非催化气固',r'固定床',r'(?:不留|没有)固体残渣|无外层阻力',r'灰壳',r'反应核'),
     ('非定态','缩粒','缩核'),'163'),
    ((r'固定床',r'径向.{0,16}pe_?r',r'轴向.{0,16}pe_?z',r'd_?p',r'液体流动',r'气体流动'),
     ('8–10','0.5–1','约 2'),'172'),
    ((r'催化剂',r'失活',r'烧结|晶型转变',r'吸附中毒|结焦'),
     ('物理','化学'),'169'),
)


def labelled_fill(q, blanks, patterns):
    results = []
    offset = 0
    for blank in blanks:
        clause = q[offset:blank.start()].strip()
        offset = blank.end()
        values = [value for pattern,value in patterns if re.search(pattern,clause)]
        if len(values)!=1:
            return None
        results.append(values[0])
    return tuple(results) if results else None


def fill_values(q):
    q = ' '.join(q.split())
    blanks = list(BLANK.finditer(q))
    if (not blanks or len(q)>340 or CHOICE.search(q) or
            re.search(r'另求|实验数据|画出|任选|错误|不为零|不等于零',q)):
        return None
    if re.search(r'arrhenius|阿伦尼乌斯|阿累尼乌斯', q):
        base10 = re.search(r'log\s*_?\s*10\s*k|\blg\s*k',q)
        if re.search(r'1000\s*/\s*t|10\^?3\s*/\s*t|1\s*/\s*\(\s*r\s*t\s*\)|\blog\s*k',q) or (
                base10 and re.search(r'\bln\s*k',q)):
            return None
        values = labelled_fill(q,blanks,(
            (r'(?:横轴|(?:ln|lg|log\s*(?:_?\s*10)?)\s*k\s*(?:对|vs\.?|相对于)).{0,12}$','1/T'),
            (r'纵轴.{0,12}$','log₁₀ k' if base10 else 'ln k'),
            (r'斜率.{0,12}$','−E_a/(R ln 10)' if base10 else '−E_a/R'),
            (r'截距.{0,12}$','log₁₀ k₀' if base10 else 'ln k₀'),
            (r'温度.{0,8}单位.{0,5}$','K'),
        ))
        return (values,'M11') if values else None
    if ('气相' in q or '理想气体' in q) and ('总级数' in q or re.search(r'\bn\s*级',q)):
        if re.search(r'k_?c|k_?p',q):
            values = labelled_fill(q,blanks,(
                (r'k_?c\s*/\s*k_?p\s*=\s*$', '(RT)ⁿ'),
                (r'(?<![a-z_/])k_?p\s*=\s*$', 'k_c/(RT)ⁿ'),
            ))
            if values:
                return values,'007'
    if re.search(r'e\s*\(\s*t\s*\)|停留时间密度',q) and not re.search(r'指定时刻|截尾|实际测量值|未归一',q):
        values = labelled_fill(q,blanks,(
            (r'(?:量纲|单位).{0,12}$', '时间⁻¹'),
            (r'(?:全时域|全程|全区间|0\s*(?:至|到)\s*∞).{0,16}积分.{0,8}$', '1'),
        ))
        if values:
            return values,'R-RTD'
    matches = [(answers,ref) for conditions,answers,ref in COURSE_FILLS
               if len(blanks)==len(answers) and all(re.search(term,q) for term in conditions)]
    if len(matches)==1:
        return matches[0]
    if len(matches)>1:
        return None
    if len(blanks)==1:
        extra = applied_fill(q)
        if extra:
            body,ref = extra
            return (body,),ref
    matches = []
    matches = []
    for chapter, pattern, body, ref in FILL_INS:
        if not re.search(pattern,q):
            continue
        if ref=='062' and not ('一级' in q and '半衰期' in q
                               and not re.search(r'非一级|(?<!不)可逆|连串|两步',q)):
            continue
        if ref=='062' and re.search(r'与初始浓度\s*'+BLANK.pattern,q):
            body = '无关'
        if ref=='V6.1-05' and not re.search(r'(?:总和|之和|相加|加上|和为|总占据|位点守恒)',q):
            continue
        if ref=='V6.1-09' and not re.search(r'单层|斜率|截距',q):
            continue
        if ref=='P6.1-13' and re.search(r'同(?:时)?控速|准稳态中间体|都限速',q):
            continue
        answers = (body,) if isinstance(body,str) else body
        if len(blanks)==len(answers):
            matches.append((answers,ref))
    if len(matches)!=1:
        return None
    return matches[0]


def fill_answer(q):
    result = fill_values(q)
    if not result:
        return None
    values,ref = result
    if len(values)==1:
        return f'填空答案  {values[0]}\n依据 [{ref}]'
    body = '\n'.join(f'第 {index} 空 {value}' for index,value in enumerate(values,1))
    return f'填空答案\n{body}\n依据 [{ref}]'


def applied_fill(q):
    if BLANK.search(q) and q.count('\n')==0:
        found = [(body,ref) for terms,body,ref in FILL_APPLICATIONS
                 if all(re.search(term,q) for term in terms)]
        scheme = re.findall(r'(?<![a-z\d])(\d*)\s*a\s*(?:→|->)\s*(\d*)\s*p(?![a-z\d+]|\s*\+)',q)
        if '理想气' in q and len(scheme)==1 and not re.search(r'非等温|副反应|反应可逆',q):
            a,b = (int(raw or '1') for raw in scheme[0])
            if a>0:
                delta = b/a-1
                if all(word in q for word in ('恒温恒压','惰性','f_t/f_t0')):
                    fractions = re.findall(r'入口\s*a\s*摩尔分率\s*('+NUMBER+r')(\s*%)?',q)
                    if len(fractions)==1:
                        y = float(fractions[0][0])/(100 if fractions[0][1] else 1)
                        if 0<y<=1:
                            found.append((f'{y*delta:.8g}','R-GAS'))
                if all(word in q for word in ('恒容','密闭','纯 a','总压','p/p0')) and re.search(r'等温|恒温',q):
                    expression = '1+X' if delta==1 else '1−X' if delta==-1 else f'1{delta:+.8g}X'
                    found.append((expression,'V2.1-31'))
        if re.search(r'每\s*kg\s*催化剂',q) and re.search(r'每\s*m\^?3\s*床层',q):
            values = re.findall(r'床层堆积密度\s*('+NUMBER+r')\s*kg/m\^?3',q)
            if len(values)==1 and float(values[0])>0:
                found.append((f'{float(values[0]):.8g}','R-RATEBASIS'))
        if len(found)==1:
            return found[0]
    return None


def numbered_fill_items(q):
    sections = list(NUMBERED_FILL.finditer(q))
    if not 2<=len(sections)<=25 or '填空' not in q[:sections[0].start()]:
        return []
    indices = [int(match[1] or match[2]) for match in sections]
    if indices!=list(range(indices[0],indices[0]+len(sections))):
        return []
    items = []
    for position,match in enumerate(sections):
        end = sections[position+1].start() if position+1<len(sections) else len(q)
        item = q[match.end():end].strip()
        if not BLANK.search(item) or re.search(r'上小题|前(?:一)?小?问|沿用前|前题结果',item):
            return []
        items.append((indices[position],item))
    return items


def fill_sheet(q):
    items = numbered_fill_items(q)
    if not items:
        return None
    answers,refs = [],[]
    for index,item in items:
        result = fill_values(item)
        if not result:
            return None
        values,ref = result
        answers.append(f'({index}) '+' ｜ '.join(values))
        refs.append(ref)
    return '填空答案\n'+'\n'.join(answers)+'\n依据 '+'、'.join(f'[{ref}]' for ref in dict.fromkeys(refs))


ADSORPTION = (
    '理想单位点模型采用局域单层吸附。相同类型的位点等价，每个位点至多被一个吸附物占据。'
    '不同类型的位点各自守恒，同类型位点上的吸附物相互竞争。'
    '吸附物之间的横向相互作用可忽略，定温下吸附参数与覆盖度无关。'
    '快的吸附与解吸取准平衡，分子吸附给出 θ_i=K_i p_i θ_*；'
    '各吸附覆盖度与空位分率之和为 1。'
)

SHORT_ANSWERS = (
    ((r'理想吸附',r'简述|说明|写出|概述|假设|条件'),
     ADSORPTION,'V6.1-05'),
    ((r'外(?:膜|扩散|传质)',r'内扩散',r'区分|排查|判断|辨别'),
     '在相同温度、组成、压力和催化剂状态下，先固定粒径增大气速。'
     '单位催化剂质量速率随气速增加，提示外膜阻力。达到流速平台后再在传热可比的条件下减小粒径。'
     '若单位质量速率随粒径减小而提高，提示内扩散。分别用气膜通量衡算和 Thiele 模数、有效因子检查。'
     '强放热题应同时核对主体至表面、表面至粒心的温差。','R-DIFFUSION'),
    ((r'停留时间分布|\brtd\b',r'微观混合|非线性反应',r'能否|是否|局限'),
     'RTD 是出口物料的时间分布，给出均值、方差、早峰和拖尾等宏观信息。'
     '不同的混合历程可以具有相同 RTD。等温、相同速率常数的一级反应可用 '
     'X=1−∫₀∞E(t)exp(−kt)dt。非线性反应还需说明离集、最大混合或其他微观混合模型。','054'),
    ((r'热稳定|点火|熄火',r'q\s*[-–—]\s*t|生热|去热',r'判别|判断|如何|简述'),
     'Q–T 图横轴为反应温度，纵轴为单位时间热量。生热与去热相等处为候选稳态。'
     '在单温度动态近似下，交点处去热斜率大于生热斜率则稳定，小于时不稳定；'
     '相切要考察邻域。若浓度和温度均有独立动态，按物料、热量联立雅可比的特征值判断。','052'),
    ((r'固定床',r'流化床',r'比较|相比|区别|优缺点|优点.{0,12}缺点'),
     '固定床颗粒静止，气体常近似平推，可用质量基准的速率积分，需核对床层压降、热点和径向传热。'
     '流化床固体混合强、温度较均匀且可进行催化剂循环，需核对气泡旁路、相间交换、夹带与返混。'
     '临界流化以压降平衡有效床重为判据。根据热量移除和催化剂使用方式选择。','056'),
    ((r'峰值|众数',r'平均停留时间|均值',r'e\s*\(\s*t\s*\)|停留时间分布',r'相等|相同|是否'),
     '峰值时刻是 E(t) 取最大值的时刻，平均停留时间是 ∫₀∞tE(t)dt。'
     '两者一般可不同。例如理想全混釜的峰值在 t=0，而均值为 τ。'
     '有限均值的对称单峰分布中二者一致。对称是足够条件之一。','R-RTD'),
    ((r'固定床',r'一维',r'二维',r'温度',r'浓度',r'区别|何时|必要'),
     '一维模型取截面平均，温度和浓度只随轴向变化。二维轴对称模型同时保留径向分布。'
     '换热壁面可能造成明显径向温度梯度和热点，大直径床中也可能出现径向浓度梯度。'
     '反应速率对温度和浓度常是非线性的，这些梯度显著时宜用二维模型。','175'),
    ((r'空时',r'反应时间',r'停留时间',r'平推流|pfr',r'关系|定义'),
     '空时是有效反应器容积除以入口体积流量。反应时间指达到指定反应程度的历时，停留时间是流体微团从进器到出器的历时。'
     '等温恒体积流量的理想平推流中，各微团历时相同，三者相等。','R-FLOW'),
    ((r'平推流|pfr',r'全混流|cstr',r'流动特征|本质差异|混合特征|流动特性'),
     '两者都是连续反应器的理想流动模型。平推流截面均匀、轴向无返混，温度和组成可沿轴向变化。'
     '理想全混流中进料瞬时混匀，全釜状态统一并等于出口状态。','R-FLOW'),
    ((r'全混釜|cstr',r'平推流|pfr',r'等温|恒温|同温',r'恒密度|等密度|恒容',
      r'正级数|不可逆一级|一级不可逆',r'相同|一致|同一',r'体积|容积',r'比较|大小'),
     '相同进料和转化率下，全混釜体积较大。正级数反应的耗率随沿程浓度下降，全混釜用较低的出口速率，'
     '等于逆速率图上的末端矩形。平推流按沿程速率积分，面积较小。','V3.3-05'),
    ((r'轴向扩散|轴向分散',r'\bpe\b|佩克莱',r'定义|物理意义|表示'),
     '轴向扩散模型在平推流的对流项上加入轴向扩散通量 −D_ax·dC/dz，以描述返混。'
     'Pe=uL/D_ax 衡量对流相对于轴向扩散的强弱，Pe 越大越接近平推流。闭式模型在 Pe→0 时趋于全混。','103'),
    ((r'气\s*[-—–]?\s*固',r'催化',r'宏观动力学',r'步骤|七步'),
     '反应物先经外扩散、内扩散到达活性位，再吸附并发生表面反应。'
     '产物依次脱附、向外内扩散、穿过气膜回到主体。吸附、表面反应和脱附属于本征动力学过程。','148'),
    ((r'langmuir|朗缪尔|hinshelwood|rideal',r'机理',r'速率方程|速率式',r'步骤|四步|一般方法'),
     '列出各基元反应，并写控速步的净速率。快步骤用准平衡表示覆盖度，同类位点用位点守恒。'
     '把覆盖度代回慢步速率式，得到分压形式。最后按题意验证假定的控速步和近似。','P6.1-13'),
    ((r'孔道|孔内',r'分子扩散',r'努森|knudsen',r'条件|机理|区别|比较'),
     '孔径远大于分子平均自由程时，以分子间碰撞为主，是分子扩散。孔径远小于自由程时，以分子与孔壁碰撞为主，是努森扩散。'
     '前者随压力升高而减弱，后者主要由孔径、温度和分子量决定。','R-PORECOMBINED'),
    ((r'内扩散(?:有效因子|有效系数|效率)',r'催化剂',r'表观速率',r'本征速率',
      r'(?:颗粒|粒子)体积',r'每克|每千克|质量',r'温度.{0,15}(?:偏差|误差)|温度校准'),
     '温度偏差会影响本征速率和孔内扩散，导致有效因子估算偏移。'
     '内扩散有效因子是同一温度和颗粒表面条件下的速率比，分子分母要统一基准。'
     '质量基准的速率乘颗粒表观密度 ρ_p＝催化剂质量/颗粒外形体积，换成颗粒体积基准后再求比值。','V7.1-17'),
    ((r'多段绝热',r'固定床',r'最佳分段|最优分段',r'进口温度|入口温度',r'极值|条件'),
     '以催化剂总量最小为目标，若分段点、各段进口温度均可独立调且最优解在可行区间内部，两条条件是：'
     '相邻两段在分界转化率处的反应速率相等。每段内放大与减小入口温度的体积影响相抵，'
     '所以在常用的单峰动力学下每段操作线穿过或接触最优温度曲线。','044'),
)


def adsorption_mechanism_answer(q):
    if not (len(q)<750 and re.search(r'理想吸附',q) and re.search(r'两类独立位点|两类不同位点',q)
            and re.search(r'表面反应.{0,8}(?:控速|控制步骤|控制步)|第三步.{0,9}控速',q)
            and re.search(r'a\s*(?:与|和|、)\s*r.{0,14}(?:第[一1]类|1号|σ_?1)',q)
            and re.search(r'(?<![a-z])b.{0,14}(?:第[二2]类|2号|σ_?2)',q)
            and re.search(r'(?<![a-z])a\s*\+\s*b\s*(?:→|->)\s*r(?![a-z+]|\s*\+)',q)
            and '分子吸附' in q and '不可逆' in q and re.search(r'推导|写出',q)):
        return None
    if re.search(r'解离|双位吸附|改变控速|液相|(?<!不)可逆|计算数值|正逆速率各|求.*具体数值',q):
        return None
    return (
        '简答\n'
        '理想单位点模型中，同类位点等价，每个位点至多吸附一个分子，吸附物横向相互作用可忽略。'
        '两类各自守恒，θ_1*+θ_A+θ_R=1，θ_2*+θ_B=1。\n'
        '快平衡给 θ_i=K_i p_i θ_*，将两类位点的覆盖度代入慢步 r=kθ_Aθ_B，得到 '
        'r=k K_A K_B p_A p_B/[(1+K_A p_A+K_R p_R)(1+K_B p_B)]。K_R 按 R 的吸附方向定义。\n'
        '依据 [R-EXAM-TWOSITE] 反应工程6.1.pdf 第 5–8、12–17 页。'
    )


def short_answer(q):
    if len(q)>330 or question_style(q)!='short':
        return None
    method_question = re.search(r'四步法|一般方法|标准.{0,12}步骤|推导.{0,18}的步骤',q)
    if (re.search(r'求数值|计算.{0,10}(?:结果|具体|转化率)|再求|分别算|多个算例'
                  r'|=\s*[+-]?\d|\d\s*(?:kpa|mol|min|°c)|给出.{0,6}完整图',q)
            or not method_question and re.search(
                r'并推导|(?:求|推导|写出|给出)[^。]{0,10}(?:速率式|动力学方程|反应级数)',q)):
        return None
    matched = [(body,ref) for conditions,body,ref in SHORT_ANSWERS
               if all(re.search(condition,q) for condition in conditions)]
    if re.search(r'非等温|不同温度|零级|负级数|回流|自催化|不同进料|不同转化率',q):
        matched = [(body,ref) for body,ref in matched if ref!='V3.3-05']
    if len(matched)==1:
        body,ref=matched[0]
        return f'简答  {body}\n依据 [{ref}]'
    return None


def composite_short_answer(q):
    if len(q)>550 or not re.search(r'简答|简述',q) or BLANK.search(q):
        return None
    if (all(term in q for term in ('流速','粒径','传热','表观活化能','扩散','本征'))
            and re.search(r'气膜|外膜',q) and re.search(r'一级|级数',q)):
        return (
            '简答\n(1) 在低转化率及其余条件相同时固定粒径、改变气速。单位质量速率随气速升高，提示外膜阻力。\n'
            '(2) 到达流速平台后再减小粒径。确认表面组成、温度可比后，速率继续升高支持内扩散。\n'
            '(3) 测主体、粒表或粒内的温差，改变散热条件排查传热。低表观活化能也可能来自覆盖度、'
            '机理或测温差异，需结合上述对照。排除传递限制后再改变 A 浓度拟合本征级数。\n'
            '依据 [R-DIFFUSION]、[V7.1-24]。'
        )
    if (all(term in q for term in ('不可逆','表面控速','位点','表观级数','微观机理'))
            and re.search(r'r1\s*=\s*[a-z]\s*p_?a\s*p_?b\s*/\s*d\^?2',q)
            and re.search(r'r2\s*=\s*[a-z]\s*p_?a\s*p_?b\s*/\s*d(?![a-z0-9^])',q)
            and re.search(r'd\s*=\s*1\s*\+\s*k_?a\s*p_?a\s*\+\s*k_?b\s*p_?b\s*\+\s*k_?p\s*p_?p',q)):
        held = re.findall(r'p_?([ab]).{0,9}p_?p.{0,5}固定',q)
        if len(held)!=1:
            return None
        changing = 'B' if held[0]=='a' else 'A'
        return (
            '简答\n两吸附态反应限速时，两个覆盖度相乘产生 D²。'
            '气相 B 与吸附态 A* 反应限速时只含一次 D，B、P 仍可竞争吸附。\n'
            f'其他分压固定时，局部级数为 1−m K_{changing}p_{changing}/D，m 分别为 2 和 1，'
            '所以低压时两式均近似一级，高压时分别趋于 −1 和 0。\n'
            '稳态速率式可以支持多种机理，可通过独立改变分压、测覆盖度或做瞬态实验来区分。\n'
            '依据 [V6.1-05] 与 [P6.1-13]。'
        )
    return None


def fixed_bed_sphere(q):
    if not (all(word in q for word in ('固定床','球形','有效扩散系数','转化率','一级','不可逆','理想气体'))
            and re.search(r'等温|恒温',q) and re.search(r'平推|活塞流',q)
            and re.search(r'忽略.{0,8}外扩散|外扩散.{0,8}可忽略',q)
            and re.search(r'忽略.{0,10}压降|压降.{0,8}可忽略|恒压|等压',q)
            and re.search(r'内扩散有效因子|内扩散有效系数',q)):
        return None
    if re.search(r'非等温|非恒温|外扩散不可忽略|压降不可忽略|拟合|另求|剖面|多反应|副反应|热效应',q):
        return None
    scheme = re.findall(r'(?<![a-z\d])a\s*(\+\s*b\s*)?(?:→|->)\s*p(?![a-z\d+]|\s*\+)',q)
    if len(scheme)!=1:
        return None

    v = r'\s*(?:为|=|:)?\s*('+NUMBER+r')\s*'
    density = r'(kg\s*/\s*m\^?3|g\s*/\s*(?:ml|cm\^?3))'
    patterns = (
        r'(?:球形(?:多孔)?催化剂(?:颗粒)?(?:的)?直径|球形直径|球粒直径|颗粒直径|d_?p)'+v+r'(mm|cm|m)\b',
        r'(?:空床(?:气)?(?:流速|速度|线速)|空塔(?:气)?(?:流速|速度|线速)|u_?0)'+v+r'm\s*/\s*s\b',
        r'(?:床层高度|床长|床高)'+v+r'm\b',
        r'(?:本征(?:反应)?速率常数|本征常数|k_?m)'+v+r'm\^?3\s*/\s*\(\s*kg(?:cat)?\s*[·*⋅]\s*s\s*\)',
        r'(?:有效扩散系数(?:\s*d_?e)?|d_?e)'+v+r'(cm|m)\^?2\s*/\s*s\b',
        r'(?:颗粒密度|ρ_?p|颗粒表观密度)'+v+density,
        r'(?:床层堆密度|床层堆积密度|催化剂堆积密度|ρ_?b)'+v+density,
    )
    data = [re.findall(pattern,q) for pattern in patterns]
    if any(len(items)!=1 for items in data):
        return None
    (dp,d_unit),velocity,bed_h,k,(de,de_unit),(rho_p,p_unit),(rho_b,b_unit) = (row[0] for row in data)
    dp = float(dp)*{'mm':1e-3,'cm':1e-2,'m':1}[d_unit]
    de = float(de)*(1e-4 if de_unit=='cm' else 1)
    rp = float(rho_p)*(1000 if p_unit.startswith('g') else 1)
    rb = float(rho_b)*(1000 if b_unit.startswith('g') else 1)
    velocity,bed_h,k = map(float,(velocity,bed_h,k))
    if not all(math.isfinite(t) and t>0 for t in (dp,de,rp,rb,velocity,bed_h,k)) or rb>=rp:
        return None
    feeds = re.findall(r'\b([ab])\s*(?:的)?摩尔分(?:数|率)'+v+r'%',q)
    inlet = {name:float(value)/100 for name,value in feeds}
    if len(inlet)!=len(feeds) or not all(0<value<1 for value in inlet.values()) or sum(inlet.values())>1:
        return None
    uses_b = bool(scheme[0])
    if uses_b and 'a' not in inlet:
        return None
    epsilon = -inlet['a'] if uses_b else 0.0

    change = ''
    if '圆柱' in q:
        if not re.search(r'高径相等|直径与高度相等|高度等于直径',q):
            return None
        if not re.search(r'(?:与|和)(?:原|该|同尺寸的)?球(?:粒|形)?.{0,5}(?:同直径|直径相同)',q):
            return None
        change = ('\n圆柱的高度等于其直径，V_p/A_p=D_p/6，与同直径球相等。'
                  '按相同 V_p/A_p 的统一几何近似，η 和 X 近似相同。'
                  '严格的扩散边值问题不同，单靠这个几何量不能断言精确转化率相等。')

    try:
        phi = dp/2*math.sqrt(k*rp/de)
        eta = sphere({'phi':str(phi)}).values['eta']
        da = eta*k*rb*bed_h/velocity
        if not math.isfinite(da) or da<=0:
            return None
        if epsilon:
            lo,hi = 0.,math.nextafter(1.,0.)
            for _ in range(70):
                x = (lo+hi)/2
                value = -(1+epsilon)*math.log1p(-x)-epsilon*x
                if value<da:
                    lo=x
                else:
                    hi=x
            x = lo
        else:
            x = -math.expm1(-da)
    except (ValueError,ArithmeticError):
        return None
    if uses_b and 'b' in inlet and x*inlet['a']>inlet['b']+1e-12:
        return (f'按 1:1 计量，B 的进料将 X_A 限制在 {inlet["b"]/inlet["a"]:.9g}。'
                '给定只含 A 的一级速率不能延伸到 B 耗尽以后。依据 [R-GAS]。')
    note = ''
    if uses_b and 'b' not in inlet:
        note = f' A+B→P 时还要求 B 足量，即 y_B0≥{x*inlet["a"]:.9g}，题干未给 B 的组成，以下转化率按该条件成立。'
    return (
        f'球粒内扩散有效因子 η={eta:.9g}，出口 X_A={x:.9g}（{x:.6%}）。{note}\n'
        f'先用颗粒密度把质量基准本征常数转为颗粒体积基准，k_v=ρ_p k_m={rp*k:.9g} s⁻¹。'
        f'R=d_p/2，代入 φ=R√(k_v/D_e)={phi:.9g}，η=3(coth φ−1/φ)/φ。\n'
        f'床层衡算使用堆积密度，Da=ηk_mρ_bL/u₀={da:.9g}。'
        f'理想气体在题给等温忽略压降下，ε={epsilon:.9g}，C_A/C_A0=(1−X)/(1+εX)。'
        '积分 −(1+ε)ln(1−X)−εX=Da；ε=0 时即 X=1−exp(−Da)。'
        f'{change}\n复核 η 在 (0,1]，并检查反应物进料计量。依据 [R-EXAM-PARTICLE]。'
    )


def course_problem_answer(question):
    q = normalize_numeric_text(question)
    if question_style(q)=='fill':
        return fill_sheet(q) or fill_answer(q)
    return (adsorption_mechanism_answer(q) or fixed_bed_sphere(q)
            or composite_short_answer(q) or short_answer(q))
