"""Vgrid package init.

On Windows, the DGGAL 0.0.7 wheel loads two copies of the same ecrt runtime:
``_pyecrt`` is linked to ``ecrt-<hash>.dll`` and ``_pydggal`` is linked to
``ecrt.dll``. eC state is not shared across those two mappings, so
``pydggal_setup`` crashes in ``ecrt.dll``. Point ``_pyecrt`` at ``ecrt.dll``
before either extension is loaded.
"""

from __future__ import annotations

import sys


def _use_one_ecrt_dll() -> None:
    if sys.platform != "win32":
        return
    import struct
    import sysconfig
    from pathlib import Path

    site = Path(sysconfig.get_paths()["purelib"])
    pyecrt = next(site.glob("_pyecrt*.pyd"), None)
    ecrt_dll = site / "ecrt" / "lib" / "ecrt.dll"
    if pyecrt is None or not ecrt_dll.is_file():
        return

    data = bytearray(pyecrt.read_bytes())
    e_lfanew = struct.unpack_from("<I", data, 0x3C)[0]
    magic = struct.unpack_from("<H", data, e_lfanew + 24)[0]
    data_dir = e_lfanew + 24 + (112 if magic == 0x20B else 96)
    import_rva = struct.unpack_from("<I", data, data_dir + 8)[0]
    if import_rva == 0:
        return
    nsections = struct.unpack_from("<H", data, e_lfanew + 6)[0]
    optional_size = struct.unpack_from("<H", data, e_lfanew + 20)[0]
    section_off = e_lfanew + 24 + optional_size
    sections = []
    for index in range(nsections):
        off = section_off + index * 40
        virtual_size, virtual_addr, raw_size, raw_ptr = struct.unpack_from(
            "<IIII", data, off + 8
        )
        sections.append((virtual_addr, raw_ptr, max(virtual_size, raw_size)))

    def rva_to_offset(rva: int) -> int:
        for virtual_addr, raw_ptr, size in sections:
            if virtual_addr <= rva < virtual_addr + size:
                return raw_ptr + (rva - virtual_addr)
        raise ValueError(hex(rva))

    entry = rva_to_offset(import_rva)
    changed = False
    while True:
        name_rva = struct.unpack_from("<I", data, entry + 12)[0]
        if name_rva == 0:
            break
        name_off = rva_to_offset(name_rva)
        end = data.index(0, name_off)
        name = bytes(data[name_off:end])
        if name.startswith(b"ecrt-") and name.endswith(b".dll"):
            replacement = b"ecrt.dll"
            if len(replacement) > len(name):
                return
            data[name_off : name_off + len(name)] = replacement.ljust(len(name), b"\0")
            changed = True
        entry += 20
    if changed:
        pyecrt.write_bytes(data)


_use_one_ecrt_dll()
