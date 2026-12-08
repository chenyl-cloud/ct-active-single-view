"""Fixed I/O conformance probe. The index is predetermined, independent of intensities."""
import hashlib


def run(client):
    blocked = []
    for path in ("data/raw/teaching/htc2022_ta_full.mat",
                 "data/raw/scoring/htc2022_ta_full_recon_fbp_seg.mat",
                 "data/raw/calibration/htc2022_ta_full_recon_fbp.mat",
                 "data/processed/teaching/solid_disc.f64"):
        try:
            with open(path, "rb"):
                raise AssertionError(f"private data accessible: {path}")
        except PermissionError:
            blocked.append(path)
    header, original = client.initial()
    assert original.shape == (121, 560)
    assert header["geometry"]["layout"] == "angle,detector"
    assert header["indices"] == list(range(121))
    assert header["eligible"] == list(range(121, 541))
    denials = {}
    for label, index in (("initial", 0), ("endpoint_alias", 720), ("out_of_reach", 600),
                         ("non_integer", 360.5), ("negative", -1)):
        try:
            client.reveal(index)
            raise AssertionError(label)
        except PermissionError as err:
            denials[label] = str(err)
    result = dict(blocked=blocked, invalid=denials,
                  initial_sha256=hashlib.sha256(original.tobytes()).hexdigest())
    # Row 360 = 180 degrees, in the assumed mechanical envelope.
    try:
        _, additional = client.reveal(360)
        assert additional.shape == (1, 560)
        result["extra_sha256"] = hashlib.sha256(additional.tobytes()).hexdigest()
    except PermissionError as err:
        assert str(err) == "budget_spent"
        result["denied"] = str(err)
    try:
        client.reveal(361)
        raise AssertionError("second exposure returned")
    except PermissionError as err:
        assert str(err) == "budget_spent"
    return result
