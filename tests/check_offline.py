"""Recompute the public fixtures without invoking an Ollama runner."""

from contextlib import redirect_stdout
from io import StringIO
import json
import math
from pathlib import Path
import re
import sys
from tempfile import TemporaryDirectory
from unittest.mock import patch


ROOT = Path(__file__).resolve().parents[1]
APP = ROOT / "助手"
DATA = ROOT / "data"
sys.path.insert(0, str(APP))

import 助手 as assistant
from 公式预览 import write_formula_preview


NUMBER = r"[+-]?(?:\d+(?:\.\d*)?|\.\d+)(?:[eE][+-]?\d+)?"


def fixtures(name):
    return json.loads((DATA / name).read_text(encoding="utf-8"))


def capture(action, *args, **kwargs):
    out = StringIO()
    with redirect_stdout(out):
        result = action(*args, **kwargs)
    return result, out.getvalue()


def labeled_values(output):
    return {key: float(value) for key, value in
            re.findall(rf"^([a-z_0-9]+) = ({NUMBER})", output, re.M)}


def near(actual, expected, tolerance):
    return math.isclose(actual, expected, rel_tol=tolerance, abs_tol=tolerance)


def check_numeric():
    rows = fixtures("数值测试.json")
    for row in rows:
        status, output = capture(assistant.show_solution, row["cmd"])
        if row["invalid"]:
            assert status == 1 and "暂不能求解" in output and row["error"] in output, (row, output)
        else:
            values = labeled_values(output)
            assert status == 0 and "依据 " in output, (row, output)
            assert all(key in values and near(values[key], expected, row["tol"])
                       for key, expected in row["expected"].items()), (row, output)
    print(f"数值测试 {len(rows)}/{len(rows)}")


class NeedsModel(Exception):
    pass


def need_model():
    raise NeedsModel


def local_reply(question):
    try:
        _, output = capture(assistant.answer, question, need_model, assistant.MODEL,
                            False, verified_route=True)
    except NeedsModel:
        return ""
    return output


def contains_answer(output, label, expected):
    if expected is None:
        return label in output
    for line in output.splitlines():
        if label in line:
            tail = line.split(label, 1)[1]
            if any(math.isclose(float(value), expected, rel_tol=2.5e-4, abs_tol=1e-9)
                   for value in re.findall(NUMBER, tail)):
                return True
    return False


def check_homework():
    examples = fixtures("动态计算器题目与测试.json")
    for row in examples:
        output = local_reply(row["question"])
        assert all(contains_answer(output, label, expected)
                   for label, expected in row["expected"]), (row["id"], output)
    guards = fixtures("动态计算器边界测试.json")
    for row in guards:
        output = local_reply(row["question"])
        needed = row["expected"]
        assert (needed is None or needed in output) and row["disallowed"] not in output, (row, output)
    print(f"动态计算器复算 {len(examples)}/{len(examples)}，适用边界 {len(guards)}/{len(guards)}")


def check_retrieval_and_slides():
    library = assistant.Library()
    retrieval = fixtures("检索测试.json")
    for question, expected in retrieval:
        matches = library.search(question)
        assert matches and matches[0]["id"] == expected, (question, expected, matches[:1])
    slides = fixtures("课件例题复算.json")
    for row in slides:
        entry = library.by_id[row["citation"]]
        assert (APP / "课程资料" / entry["source_file"]).read_bytes().startswith(b"%PDF-"), entry["ref"]
        flag, text = row["command"]
        if flag == "--算":
            status, output = capture(assistant.show_calculation, text)
            values = {"number": float(output.strip())}
        else:
            assert flag == "--解"
            status, output = capture(assistant.show_solution, text)
            values = labeled_values(output)
        assert status == 0 and all(key in values and near(values[key], expected, 5e-6)
                                   for key, expected in row["expected"].items()), (row, output)
    print(f"检索 {len(retrieval)}/{len(retrieval)}，课件复算 {len(slides)}/{len(slides)}")


def check_preview():
    with TemporaryDirectory() as directory:
        path = Path(directory) / "answer.html"
        write_formula_preview("查表 <img src=x>", r"结论 $V=\frac{Q}{k}$", path)
        output = path.read_text(encoding="utf-8")
        assert "Content-Security-Policy" in output and "renderMathInElement" in output
        assert "&lt;img src=x&gt;" in output and "<img src=x>" not in output
    print("本地公式预览通过")


def forbid_network(*args, **kwargs):
    raise AssertionError("本机测试意外调用了 Ollama")


def main():
    with patch.object(assistant, "ensure_ollama", forbid_network), \
         patch.object(assistant, "local_request", forbid_network):
        check_numeric()
        check_homework()
        check_retrieval_and_slides()
        check_preview()


if __name__ == "__main__":
    main()
