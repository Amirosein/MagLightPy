import numpy as np
import logging
from pathlib import Path
import textwrap
import re


# check if group / snapshot file exists
def sf_exst(path: Path) -> bool:
    if not path.parent.is_dir():
        return False
    if path.is_file():
        return True
    pattern = re.compile(rf"{re.escape(path.name)}\.\d+")
    return any(p.is_file() and pattern.fullmatch(p.name) for p in path.parent.iterdir())


def first_sn_file(sn_path: Path) -> Path | None:
    if sn_path.is_file():
        return sn_path
    return min(
        (
            p
            for p in sn_path.parent.glob(f"{sn_path.name}.*")
            if p.is_file() and p.suffix[1:].isdigit()
        ),
        key=lambda p: int(p.suffix[1:]),
        default=None,
    )


# logging setup for the lightcone pipeline
class myFormatter(logging.Formatter):
    def format(self, record: logging.LogRecord) -> str:
        if getattr(record, "plain", False):
            return record.getMessage()
        return super().format(record)


logger = logging.getLogger("lightcone")


def setup_logging(output_dir: str | Path) -> logging.Logger:
    output_dir = Path(output_dir)

    logger.setLevel(logging.INFO)
    logger.handlers.clear()
    logger.propagate = False

    file_handler = logging.FileHandler(
        output_dir / "lightcone.log",
        mode="w",
        encoding="utf-8",
    )
    file_handler.setFormatter(
        myFormatter(
            "%(asctime)s - %(levelname)s - %(message)s",
            datefmt="%Y-%m-%d %H:%M:%S",
        )
    )
    logger.addHandler(file_handler)
    return None


def myprint(
    message: object,
    *,
    plain: bool = False,
) -> None:
    text = str(message)
    print(text)

    # log_text = " ".join(text.splitlines()).strip()
    log_text = textwrap.fill(" ".join(text.splitlines()), width=124)
    logger.info("%s", log_text, extra={"plain": plain})


def myArrPrint(title: str, arr: np.ndarray) -> None:
    sepline()
    myprint(title)
    myprint(arr, plain=True)
    sepline()


def sepline() -> None:
    myprint("=" * 72, plain=True)


def filter_dict(data: dict, selection: np.ndarray) -> dict:
    selection = np.asarray(selection)
    if selection.ndim != 1 or selection.dtype.kind not in "biu":
        raise ValueError("selection must be a 1D boolean mask or integer indices")
    return {
        key: (
            value[selection]
            if isinstance(value, np.ndarray)
            and value.ndim > 0
            and len(value) == len(selection)
            else value
        )
        for key, value in data.items()
    }


def sub_file_content(input_file: Path | str, output_file: Path, replacements: dict):
    if isinstance(input_file, Path):
        if not input_file.is_file():
            raise FileNotFoundError(f"File not found: {input_file}")
        content = input_file.read_text()
    else:
        content = input_file
    pattern = re.compile("|".join(re.escape(key) for key in replacements))
    content = pattern.sub(lambda match: replacements[match.group()], content)
    output_file.write_text(content)


def mytime(elapsed_time: float) -> tuple[int, int, int]:
    hours, remainder = divmod(int(elapsed_time), 3600)
    minutes, seconds = divmod(remainder, 60)
    return hours, minutes, seconds
