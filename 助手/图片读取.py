"""Offline question-image loading and text layout."""
import base64
import json
from pathlib import Path
import shlex
import subprocess
from tempfile import TemporaryDirectory

ROOT = Path(__file__).resolve().parent
OCR_PYTHON = ROOT/'文字识别环境'/'bin'/'python'
OCR_WORKER = ROOT/'文字识别.py'
HEIF_BRANDS = (b'heic', b'heix', b'hevc', b'hevx', b'heim', b'heis',
               b'hevm', b'hevs', b'mif1', b'msf1')
IMAGE_FORMATS = 'PNG、JPEG 或 HEIC'


def question_image_path(value):
    path = Path(value).expanduser()
    if not path.is_file():
        try:
            parts = shlex.split(value)
        except ValueError as error:
            raise ValueError('图片路径的引号不完整。请重新拖入图片文件。') from error
        if len(parts) != 1 or not Path(parts[0]).expanduser().is_file():
            raise ValueError(f'找不到图片。请拖入一个 {IMAGE_FORMATS} 文件。')
        path = Path(parts[0]).expanduser()

    with path.open('rb') as stream:
        signature = stream.read(32)
    if signature.startswith((b'\x89PNG\r\n\x1a\n', b'\xff\xd8\xff')):
        return path, False
    if signature[4:8] == b'ftyp' and any(
            signature[i:i+4] in HEIF_BRANDS for i in (8, 16, 20, 24, 28)):
        return path, True
    raise ValueError(f'请选择 {IMAGE_FORMATS} 图片。')


def load_question_image(value):
    path, heif = question_image_path(value)
    if heif:
        with TemporaryDirectory(prefix='反应工程题图-') as directory:
            converted = Path(directory) / '题图.jpg'
            try:
                subprocess.run(['/usr/bin/sips', '-s', 'format', 'jpeg', '-s', 'formatOptions', '92',
                                '-Z', '2200', str(path.resolve()), '--out', str(converted)],
                               capture_output=True, check=True, timeout=60)
                content = converted.read_bytes()
            except (OSError, subprocess.SubprocessError) as error:
                raise ValueError('本机未能解码这张 HEIC 图片。') from error
    else:
        content = path.read_bytes()
    return path.name, base64.b64encode(content).decode('ascii')


def layout_transcription(boxes):
    # Keep the recognizer's reading order for prose. Nearby fragments at the same height
    # belong on one line, with separate cells kept visible for checking.
    rows = []
    for box in boxes:
        if not box['text'].strip():
            continue
        if rows:
            previous = rows[-1][-1]
            same_line = abs(previous['y'] - box['y']) < 0.65 * max(previous['height'], box['height'])
            separate = all(box['x'] + box['width'] <= cell['x'] + 0.008
                           or cell['x'] + cell['width'] <= box['x'] + 0.008 for cell in rows[-1])
            if same_line and separate:
                rows[-1].append(box)
                continue
        rows.append([box])

    return '\n'.join(' | '.join(cell['text'].strip() for cell in sorted(row, key=lambda cell: cell['x']))
                     for row in rows)


def local_image_transcription(path):
    path, heif = question_image_path(str(path))
    try:
        result = subprocess.run([str(OCR_PYTHON), '-B', str(OCR_WORKER),
                                 str(path.resolve()), 'heif' if heif else 'bitmap'],
                                capture_output=True, encoding='utf-8', check=True, timeout=65)
        return layout_transcription(json.loads(result.stdout))
    except (OSError, subprocess.SubprocessError, ValueError) as error:
        raise RuntimeError('本机文字识别未能读取这张图片。') from error
