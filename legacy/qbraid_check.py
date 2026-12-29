"""List the qBraid devices on this account, with prices. Read-only, submits nothing.

NOT USED IN THE FINAL STUDY. The emulator route was dropped on 27 December 2026 (see
notes/scope_change.md). Kept for the record: do not submit jobs with it.

python legacy/qbraid_check.py
"""

import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))

from legacy.run_qbraid import NO_ACCESS, get_provider  # noqa: E402

WANTED = {
    "quantinuum:quantinuum:sim:h2-1le": "26 qubits, noiseless",
    "quantinuum:quantinuum:sim:h2-emulator": "26 qubits, H2 noise model",
}


def price(device) -> str:
    p = device.pricing
    if p is None:
        return "unknown"
    return f"{p.perTask}/task {p.perShot}/shot {p.perMinute}/min"


def main() -> None:
    # The client is used directly because provider.get_devices() hides some devices.
    devices = sorted(get_provider().client.list_devices(), key=lambda d: d.qrn)
    print(f"{'device':<42} {'status':<12} {'qubits':>6}  price (credits)")
    for d in devices:
        access = "" if d.directAccess else "  (no direct access)"
        qubits = d.numberQubits or "-"
        print(f"{d.qrn:<42} {d.status.value:<12} {qubits:>6}  {price(d)}{access}")

    found = {d.qrn: d for d in devices}
    print()
    for device_id, note in WANTED.items():
        d = found.get(device_id)
        state = f"AVAILABLE, {d.status.value}, {price(d)}" if d else "NOT AVAILABLE"
        print(f"{device_id} ({note}): {state}")
    if not all(w in found for w in WANTED):
        print(NO_ACCESS)


if __name__ == "__main__":
    main()
