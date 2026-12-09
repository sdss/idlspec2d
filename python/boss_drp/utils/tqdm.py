import sys
import time
from datetime import datetime

from tqdm.auto import tqdm
from boss_drp.utils.splog import splog


class progress:
    def __init__(
        self,
        iterable=None,
        total=None,
        desc=None,
        log_every=10,
        print_func=None,
        **kwargs,
    ):
        self.iterable = iterable
        self.total = total
        self.desc = desc or "Progress"
        self.log_every = log_every
        self.print_func = print_func or splog.info

        self.is_tty = sys.stderr.isatty()
        self.disable = kwargs.pop("disable", False)

        self._i = 0
        self._start = time.monotonic()
        self._last_logged = 0
        self._closed = False

        if self.total is None and iterable is not None:
            try:
                self.total = len(iterable)
            except (TypeError, AttributeError):
                pass

        if self.is_tty and not self.disable:
            self._pbar = tqdm(
                iterable=None,
                total=self.total,
                desc=desc,
                **kwargs,
            )
        else:
            self._pbar = None

    def __iter__(self):
        if self.iterable is None:
            raise TypeError("tqdm iterable is None")

        try:
            for item in self.iterable:
                yield item
                self.update(1)
        finally:
            self.close()

    def update(self, n=1):
        if self._closed:
            return

        self._i += n

        if self.disable:
            return

        if self._pbar is not None:
            self._pbar.update(n)
        elif self.log_every and (
            self._i // self.log_every
            > self._last_logged // self.log_every
        ):
            self._log_progress()

    def _log_progress(self):
        elapsed = time.monotonic() - self._start
        rate = self._i / elapsed if elapsed > 0 else 0

        msg = f"{self.desc}: {self._i}"

        if self.total is not None:
            pct = 100 * self._i / self.total if self.total else 100
            msg += f"/{self.total} ({pct:.1f}%)"

        msg += f" | {rate:.2f} it/s"

        timestamp = datetime.now().strftime("%Y-%m-%d %H:%M:%S")
        msg += f" [{timestamp}]"

        self.print_func(msg)
        self._last_logged = self._i

    def close(self):
        if self._closed:
            return

        self._closed = True

        if self._pbar is not None:
            self._pbar.close()

        elif not self.disable and self._i > self._last_logged:
            self._log_progress()

    def __enter__(self):
        return self

    def __exit__(self, exc_type, exc_value, traceback):
        self.close()
        return False

    @property
    def n(self):
        return self._i

    def set_description(self, desc, refresh=True):
        self.desc = desc

        if self._pbar is not None:
            self._pbar.set_description(desc, refresh=refresh)

    def set_postfix(self, ordered_dict=None, refresh=True, **kwargs):
        if self._pbar is not None:
            self._pbar.set_postfix(
                ordered_dict=ordered_dict,
                refresh=refresh,
                **kwargs,
            )

    def refresh(self):
        if self._pbar is not None:
            self._pbar.refresh()