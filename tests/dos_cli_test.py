"""End-user DOS CLI contract; fixtures are not a physical validation dataset."""
import json
import os
from pathlib import Path
import subprocess
import sys
import tempfile

exe = sys.argv[1]


def invoke(path, *args):
    return subprocess.run([exe, "--dos-file", str(path), *args], capture_output=True)


def parsed(result, expected):
    assert result.returncode == expected, (result.returncode, result.stdout, result.stderr)
    return json.loads(result.stdout.decode("utf-8"))


with tempfile.TemporaryDirectory(prefix="ethermo-dos-") as temp:
    path = Path(temp) / "задание.txt"

    def job(text, *args):
        path.write_text(text, encoding="utf-8")
        return invoke(path, *args)

    result = job("<Noion<Step>P=.01,T=4000,-500,3000,(20%CO2),(80%O2);")
    obj = parsed(result, 0)
    assert obj["kind"] == "dos_job" and obj["status"] == "complete"
    provenance = obj["thermodynamic_data"]
    assert provenance["kind"] == "NASA9_pinned" and provenance["standard_pressure_Pa"] == 100000
    assert provenance["revision"] == "2f79a647e85737742fb08a127da00d1ea1d069da"
    assert provenance["upstream_sha256"] == "fa7746572952d74e249e818a82a35c113829742fb421a308e167185528884363"
    assert obj["input"]["basis_kg"] == 1 and obj["input"]["pressure_unit"] == "MPa"
    assert abs(obj["input"]["element_moles"]["C"] - 4.54447335234438) < 1e-8
    assert [point["value"] for point in obj["points"]] == [4000, 3500, 3000]
    assert all(point["status"] == "ok" and point["parameter"] == "T" for point in obj["points"])

    result = job("<Noion>P=.1,I=-13400,[H]=2,[O]=1;", "--candidates", "H2O", "--t-min", "300", "--t-max", "1000")
    obj = parsed(result, 0)
    assert abs(obj["points"][0]["result"]["tp_result"]["temperature_K"] - 310.640096664) < 1e-5
    assert obj["points"][0]["parameter"] is None and obj["points"][0]["value"] is None

    # The first point is outside the NASA interval; following valid points must
    # still be returned instead of aborting or fabricating its composition.
    result = job("<Noion<List>P=.1,T=180,200,220,[H]=2,[O]=1;", "--candidates", "H2O")
    obj = parsed(result, 3)
    assert obj["status"] == "partial"
    assert obj["thermodynamic_data"] == provenance
    assert [point["status"] for point in obj["points"]] == ["error", "ok", "ok"]
    assert "result" not in obj["points"][0] and obj["points"][0]["error"]

    invalid = [
        "<Ion>P=.1,T=3000,[H]=2,[O]=1;",
        "<Noion>P=.1,T=3000,[H]=2,[O]=1",
        "<Noion>P=.1,T=3000,[H]=2,[O]=1;extra",
        "<Noion<List>P=.1,T=1000,1100,1250,[H]=2,[O]=1;",
        "<Noion>P=.1,T=3000,(1e-300%H2),(1e300%O2);",
        "<Noion>P=.1,T=300,(100%C1e300C1);",
        "<Noion>P=.1,T=300,(100%C1C1e300);",
    ]
    for text in invalid:
        result = job(text)
        assert result.returncode == 2 and not result.stdout, (text, result.returncode, result.stdout)
        assert b"line " in result.stderr and b"column " in result.stderr, result.stderr

    # Python indexes Unicode code points independently of the parser's byte
    # offsets. Tabs count as one code point; CRLF starts a new line at LF.
    def expect_bad_number_at(text, marker="bad", *args):
        result = job(text, *args)
        prefix = text[:text.index(marker)]
        line = prefix.count("\n") + 1
        column = len(prefix.rsplit("\n", 1)[-1]) + 1
        expected = f"line {line}, column {column}: expected decimal number".encode("ascii")
        assert result.returncode == 2 and not result.stdout, (result.returncode, result.stdout)
        assert expected in result.stderr, (text, expected, result.stderr)

    expect_bad_number_at("<Noion> P=bad,T=300,[H]=2;")
    expect_bad_number_at("<Noion> VAR=Я,P=bad,T=300,[H]=2;")
    expect_bad_number_at("<Noion> VAR=Я😀é,P=bad,T=300,[H]=2;")
    expect_bad_number_at("<Noion>\r\n\tVAR=Я😀,P=bad,T=300,[H]=2;")
    eof = "<Noion> VAR=Я😀,P=.1,T=300,[H]=2"
    result = job(eof)
    expected = f"line 1, column {len(eof) + 1}: expected ','".encode("ascii")
    assert result.returncode == 2 and not result.stdout and expected in result.stderr, result.stderr

    result = job("<Noion>P=.1,T=3000,(20%CO2),(20%O2);", "--dos-output")
    assert result.returncode == 0, result.stderr
    report = result.stdout.decode("utf-8")
    assert provenance["kind"] in report and provenance["revision"] in report and provenance["upstream_sha256"] in report
    assert "Стандартное давление модели, Па = 100000" in report
    assert "40%" in report and "50%" in report and "normalized" in report
    assert "недоступно" in report and "не доказывает отсутствия сажи" in report

    result = job("<Noion>P=.1,T=3000,[H]=2,[O]=1;", "--t-min", "300")
    assert result.returncode == 2 and not result.stdout and result.stderr
    result = job("<Noion>P=.1,T=3000,[H]=2,[O]=1;", "--temperature", "3000")
    assert result.returncode == 2 and not result.stdout and result.stderr

    # Metadata may contain CP866; DOS syntax remains ASCII. Decoding must be
    # selected explicitly, never guessed from bytes.
    text = "<Noion>VAR=Привет,P=.1,T=3000,[H]=2,[O]=1;"
    path.write_bytes(text.encode("cp866"))
    invalid_utf8 = invoke(path)
    assert invalid_utf8.returncode == 2 and not invalid_utf8.stdout
    if os.name == "nt":
        decoded = parsed(invoke(path, "--dos-encoding", "cp866"), 0)
        assert decoded["input"]["encoding"] == "cp866" and "Привет" in decoded["input"]["source_text"]
        cp866_error = "<Noion> VAR=Я,P=bad,T=300,[H]=2;"
        path.write_bytes(cp866_error.encode("cp866"))
        result = invoke(path, "--dos-encoding", "cp866")
        expected = f"line 1, column {cp866_error.index('bad') + 1}: expected decimal number".encode("ascii")
        assert result.returncode == 2 and not result.stdout and expected in result.stderr, result.stderr

print("DOS CLI contract: PASS")
