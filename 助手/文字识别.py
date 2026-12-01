"""Read a local photo using the bundled Chinese ONNX recognition weights."""
import json
from pathlib import Path
import re
import subprocess
import sys
from tempfile import TemporaryDirectory
import unicodedata

import numpy as np
from PIL import Image, ImageFilter, ImageOps
import rapidocr
from rapidocr import RapidOCR


ARROW = re.compile(r'(?:[—－-]*→|[—－-]+>|⇌|↔|⇄)')
DASH_BETWEEN_SPECIES = re.compile(r'(?<=[A-Za-z0-9)])[—－-]+(?=[A-Z])')


def read_picture(path, heif):
    with TemporaryDirectory(prefix='反应工程文字识别-') as directory:
        if heif:
            converted = Path(directory)/'已转正题图.png'
            decoder = Path(__file__).resolve().with_name('题图OCR')
            subprocess.run([str(decoder), str(path), str(converted)], check=True, timeout=20)
            path = converted
        with Image.open(path) as picture:
            return ImageOps.exif_transpose(picture).convert('RGB')


def image_array(picture):
    return np.ascontiguousarray(np.asarray(picture)[:, :, ::-1])


def maybe_missing_arrow(text):
    if ARROW.search(text):
        return False
    compact = re.sub(r'\s+','', unicodedata.normalize('NFKC',text))
    return bool(re.search(r'[A-Z][A-Za-z0-9]*[—－-]+[A-Z]',compact)
                or ('+' in compact and re.fullmatch(r'[A-Z][A-Za-z0-9()+\[\]]+',compact)))


def comparison_text(text):
    normalized = unicodedata.normalize('NFKC', text)
    normalized = ARROW.sub('', normalized)
    normalized = re.sub(r'\s+', '', normalized)
    return DASH_BETWEEN_SPECIES.sub('', normalized)


def recovered_arrows(draft, rescanned):
    alternatives = {}
    for text in rescanned:
        if ARROW.search(text):
            canonical = re.sub(r'[—－-]+(?=→)', '', text)
            alternatives.setdefault(comparison_text(text), set()).add(canonical)

    revised = []
    for text in draft:
        choices = alternatives.get(comparison_text(text), ()) if maybe_missing_arrow(text) else ()
        # A second optical reading can restore an arrow without rewriting the
        # rest of the line, including any printed numbers or unit symbols.
        revised.append(next(iter(choices)) if len(choices)==1 else text)
    return revised


def recognize(path, heif):
    picture = read_picture(path, heif)
    width,height = picture.size
    weights = Path(rapidocr.__file__).resolve().parent/'models'
    detection = weights/'PP-OCRv6_det_small.onnx'
    recognition = weights/'PP-OCRv6_rec_small.onnx'
    if not detection.is_file() or not recognition.is_file():
        raise RuntimeError('本机 OCR 权重文件缺失。')
    ocr = RapidOCR(params={'Global.log_level':'warning', 'Global.use_cls':False,
                          'Global.max_side_len':2400,
                          'Det.model_path':str(detection), 'Rec.model_path':str(recognition),
                          'EngineConfig.onnxruntime.intra_op_num_threads':2,
                          'EngineConfig.onnxruntime.inter_op_num_threads':1})
    results = ocr(image_array(picture))
    if results.boxes is None or results.txts is None:
        return []
    texts = results.txts
    if any(maybe_missing_arrow(text) for text in texts):
        clearer = ImageOps.autocontrast(picture, cutoff=1).filter(
            ImageFilter.UnsharpMask(radius=1.2, percent=160, threshold=2))
        rescanned = ocr(image_array(clearer))
        if rescanned.txts:
            texts = recovered_arrows(texts, rescanned.txts)
    boxes = []
    for box,text in zip(results.boxes, texts, strict=True):
        x, y = box.min(axis=0)
        right, bottom = box.max(axis=0)
        boxes.append(dict(text=text, x=float(x/width), y=float(1-(y+bottom)/(2*height)),
                          width=float((right-x)/width), height=float((bottom-y)/height)))
    return boxes


if __name__ == '__main__':
    picture = Path(sys.argv[1])
    print(json.dumps(recognize(picture, sys.argv[2]=='heif'), ensure_ascii=False))
