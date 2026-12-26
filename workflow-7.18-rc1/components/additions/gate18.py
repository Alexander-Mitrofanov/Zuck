"""First-scan screening. This module has no annotation or placement inputs."""


def family_features(v):
    n = v["words"]
    if n < 2 or v["pairs"] < 2 or not 19 <= v["length"] <= 54:
        raise ValueError("Malformed first-pass evidence")
    x = {
        k: v[k]
        for k in (
            "pairs",
            "words",
            "score",
            "letters",
            "length",
            "ends",
            "both",
            "diverse",
            "common",
            "mean",
        )
    }
    x.update(
        most=max(v["left_max"], v["right_max"]),
        least=min(v["left_max"], v["right_max"]),
        sides=max(v["left"], v["right"]),
        high_variety=max(v["before"], v["after"]),
        rich=max(v["first"], v["last"]),
        fraction=v["ends"] / n,
        dual=v["both"] / n,
        density=n / v["pairs"],
        variety=v["diverse"] / n,
        balance=min(v["before"], v["after"]) / max(1, v["before"], v["after"]),
        size_delta=abs(v["mean"] - v["common"]),
    )
    return x


def allow(v, rule, confidence=None):
    form = rule["kind"]
    if form == "none":
        return True
    if form == "count":
        return v["pairs"] >= rule["n"]
    if form == "score":
        return v["score"] >= rule["p"]
    if form in ("model", "cost"):
        if confidence is None or not 0 <= confidence <= 1:
            raise ValueError("Missing or invalid prediction")
        return confidence >= rule["p"] or v["score"] >= rule.get("protect", 2)
    weak = v["score"] < rule["p"] and v["diverse"] < rule["d"]
    if not weak:
        return True
    if form == "joint":
        return False
    if form == "length":
        return v["length"] >= rule["length"]
    if form == "ends":
        return v["both"] >= rule["both"] and v["letters"] >= 2
    if form == "many":
        return v["words"] >= rule["n"]
    if form == "varied":
        return v["most"] <= rule["fraction"]
    raise ValueError("Unknown selector")


def screened(owners, scores, raw, config, model):
    from runrapid import score

    selected = []
    audit = {}
    rule = config["rule"]
    forest = rule["kind"] in {"model", "cost"}
    if bool(model) != forest:
        raise ValueError("Incorrect family model")
    for t in owners:
        v = dict(raw[t], score=scores[t])
        row = family_features(v)
        p = score(model, row) if forest else None
        keep = allow(row, rule, p)
        audit[t] = dict(
            score=scores[t],
            diverse=v["diverse"],
            pairs=v["pairs"],
            length=v["length"],
            screen=p,
            kept=int(keep),
        )
        if keep:
            selected.append(t)
    return selected, audit
