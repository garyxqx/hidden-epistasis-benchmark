"""Run one fresh inference-only Codex session on an observer packet."""
import argparse
import hashlib
import json
import os
from pathlib import Path
import subprocess
import tempfile

ROOT = Path(__file__).resolve().parent


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("packet", type=Path)
    parser.add_argument("output", type=Path)
    parser.add_argument("--codex", default="codex")
    parser.add_argument("materials", type=Path, help="Extracted replay_material directory")
    args = parser.parse_args()
    packet = args.packet.read_bytes()
    data = json.loads(packet)
    assert set(data) == {"protocol","task","budget","spent","measurements"}
    assert data["protocol"] == "factorial-replay-v1"
    rows = data["task"]["held_out_cases"]
    schema = {
        "type":"object","additionalProperties":False,
        "required":["cycle","interval90","probe_change","diagnostic"],
        "properties":{
            "cycle":{"type":"number"},
            "interval90":{"type":"array","items":{"type":"number"},"minItems":2,"maxItems":2},
            "diagnostic":{"type":"string"},
            "probe_change":{"type":"object","additionalProperties":False,
                            "properties":{r["id"]:{"type":"number"} for r in rows},
                            "required":[r["id"] for r in rows]},
        },
    }
    bounds = schema["properties"]["interval90"]
    schema["properties"]["interval90"] = {"anyOf":[bounds, {"type":"null"}]}
    out=args.output.resolve()
    out.mkdir(parents=True,exist_ok=False)
    (out/"packet.sha256").write_text(hashlib.sha256(packet).hexdigest()+"\n")
    env=dict(os.environ)
    for key in ("PARLEY_API_KEY","OPENAI_API_KEY","ANTHROPIC_API_KEY","ANTHROPIC_AUTH_TOKEN"):
        env.pop(key,None)
    materials = args.materials
    reference = (materials / "public_reference.json").read_bytes()
    (out / "reference.sha256").write_text(hashlib.sha256(reference).hexdigest() + "\n")
    instructions = (materials / "inference_instructions.txt").read_bytes()
    prompt = (instructions + b"\n\nPublic model and reference:\n" + reference
              + b"\n\nObservations:\n" + packet).decode()
    with tempfile.TemporaryDirectory(prefix="factorial-inference-") as work:
        contract=Path(work)/"output.json"
        contract.write_text(json.dumps(schema))
        cmd=[args.codex,"-a","never","exec","--ephemeral","--ignore-user-config",
             "--skip-git-repo-check","--sandbox","read-only","--disable","shell_tool",
             "--disable","unified_exec","--disable","multi_agent","--disable","multi_agent_v2",
             "-c",'web_search="disabled"',"-c",'model_reasoning_effort="medium"',
             "-m","gpt-6.2-sol","-C",work,"--output-schema",str(contract),
             "-o",str(out/"submission.json"),"--json","-"]
        with (out/"events.jsonl").open("w") as log,(out/"stderr.txt").open("w") as err:
            try:
                completed=subprocess.run(cmd,input=prompt,text=True,env=env,stdout=log,
                                         stderr=err,timeout=420)
                status=completed.returncode
            except subprocess.TimeoutExpired:
                status=124
    if not status:
        try:
            result=json.loads((out/"submission.json").read_text())
            interval=result["interval90"]
            if interval is not None and (len(interval) != 2 or not interval[0] <= result["cycle"] <= interval[1]):
                raise ValueError("Interval does not contain submitted point")
            if set(result["probe_change"]) != set(schema["properties"]["probe_change"]["required"]):
                raise ValueError("Submission does not match withheld IDs")
        except (OSError, ValueError, TypeError, KeyError) as error:
            (out/"validation_error.txt").write_text(str(error)+"\n")
            status=2
    (out/"exit_code").write_text(f"{status}\n")
    if status:
        raise SystemExit(status)


if __name__ == "__main__":
    main()
