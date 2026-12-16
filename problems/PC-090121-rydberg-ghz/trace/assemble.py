"""Assemble the shortest accepted point retained by each continuation run."""
import json
from pathlib import Path

data = json.loads(Path("p2/submission/submission.json").read_text())
names = ["warm1", "warm2", "warm3plus"]
for key, name in zip(data["tiers"], names, strict=True):
    original = sum(data["tiers"][key]["dt"])
    pulse = json.loads(Path(name + ".json").read_text())
    final = sum(pulse["dt"])
    if final >= original:
        raise ValueError("time failed to decrease")
    print(f"{name} {key} K={len(pulse['dt'])} T_old={original:.12f} T_new={final:.12f}")
    data["tiers"][key] = pulse
Path("submission.json").write_text(json.dumps(data, indent=2)+"\n")
