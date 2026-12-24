from __future__ import annotations

import pickle
from os import PathLike
from pathlib import Path
from typing import Any, Self

protocol = 4


class PersistentDict(dict):
    """Persistent dictionary"""

    def __init__(
        self, filename: str | PathLike[str], flag: str = "c", *args: Any, **kwds: Any
    ) -> None:
        self.filename = filename
        self.flag = flag  # r=readonly, c=create,write,read
        try:
            with Path(self.filename).open("rb") as f:
                self.update(pickle.load(f))
        except OSError as err:
            if self.flag == "r":
                msg = f"Cannot open file {self.filename}"
                raise OSError(msg) from err
        dict.__init__(self, *args, **kwds)

    def sync(self) -> None:
        if self.flag == "r":
            return
        with Path(self.filename).open("wb") as f:
            pickle.dump(dict(self), f, protocol)

    def close(self) -> None:
        self.sync()

    def __enter__(self) -> Self:
        return self

    def __exit__(self, *exc_info: object) -> None:
        self.close()


# <LICENSE>
# Copyright 2018 HGVS Contributors (https://github.com/biocommons/hgvs)
#
# Licensed under the Apache License, Version 2.0 (the "License");
# you may not use this file except in compliance with the License.
# You may obtain a copy of the License at
#
#     http://www.apache.org/licenses/LICENSE-2.0
#
# Unless required by applicable law or agreed to in writing, software
# distributed under the License is distributed on an "AS IS" BASIS,
# WITHOUT WARRANTIES OR CONDITIONS OF ANY KIND, either express or implied.
# See the License for the specific language governing permissions and
# limitations under the License.
# </LICENSE>
