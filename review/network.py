"""Deterministic, project-local screening and evidence graph."""

import hashlib
import json
from collections import Counter
from math import sqrt

from sklearn.cluster import KMeans
from sklearn.feature_extraction.text import TfidfVectorizer
from sklearn.linear_model import LogisticRegression
from threadpoolctl import threadpool_limits


def digest(value):
    return hashlib.sha256(
        json.dumps(value, ensure_ascii=False, sort_keys=True).encode()
    ).hexdigest()


def fingerprints(records):
    keys = ("title", "abstract", "year", "flags", "types", "decision", "refs")
    return {p["pmid"]: digest({k: p.get(k) for k in keys}) for p in records}


def network(records, question=""):
    if not records:
        return {
            "nodes": [],
            "edges": [],
            "queue": [],
            "trained": False,
            "topics": [],
            "foundations": [],
        }
    docs = sorted(records, key=lambda p: p["pmid"])
    texts = [p["title"] + " " + p["title"] + " " + p["abstract"] for p in docs]
    vec = TfidfVectorizer(stop_words="english", max_features=24000, sublinear_tf=True)
    try:
        x = vec.fit_transform(texts)
    except ValueError:
        x = vec.fit_transform(["unknown"] * len(docs))
    words = vec.get_feature_names_out()
    ids = [p["pmid"] for p in docs]
    known = set(ids)
    edges = []
    counts = Counter()
    for p in docs:
        for target in p.get("refs", []):
            if target == p["pmid"]:
                continue
            counts[target] += 1
            if target in known:
                edges.append(
                    {"source": p["pmid"], "target": target, "kind": "citation"}
                )
    y = [p["decision"] for p in docs]
    labels = [i for i, d in enumerate(y) if d in ("纳入", "排除")]
    trained = min(y.count("纳入"), y.count("排除")) >= 2
    with threadpool_limits(limits=1):
        k = min(10, max(1, round(sqrt(len(docs) / 2))), len(set(texts)))
        clusters = KMeans(n_clusters=k, random_state=42, n_init=5).fit(x)
        topics = [
            " · ".join(words[center.argsort()[::-1][:3]])
            for center in clusters.cluster_centers_
        ]
        relevance = (x @ vec.transform([question]).T).toarray().ravel()
        if trained:
            model = LogisticRegression(class_weight="balanced", random_state=42)
            model.fit(x[labels], [int(y[i] == "纳入") for i in labels])
            scores = model.predict_proba(x)[:, 1]
        else:
            scores = relevance
        # Small blocks avoid a dense N by N matrix.
        pairs = set()
        for start in range(0, len(docs), 64):
            block = (x[start : start + 64] @ x.T).toarray()
            for i, sim in enumerate(block, start):
                sim[i] = 0
                j = int(sim.argmax())
                pair = tuple(sorted((i, j)))
                if sim[j] >= 0.12 and pair not in pairs:
                    pairs.add(pair)
                    edges.append(
                        {
                            "source": ids[i],
                            "target": ids[j],
                            "kind": "similarity",
                            "weight": round(float(sim[j]), 3),
                        }
                    )
    nodes = [
        {
            "pmid": ids[i],
            "year": p["year"],
            "title": p["title"],
            "topic": int(clusters.labels_[i]),
            "decision": y[i],
            "inbound": counts[ids[i]],
            "score": round(float(scores[i]), 5),
            "flags": p["flags"],
        }
        for i, p in enumerate(docs)
    ]
    pool = {i for i, d in enumerate(y) if d == "待筛"}
    queue = []
    seen = Counter()
    while pool:
        slot = len(queue) % 5
        if trained and slot == 3:
            key = lambda i: (abs(scores[i] - 0.5), ids[i])
            why = "边界复核"
        elif slot == 4 or (not trained and not relevance.any()):
            key = lambda i: (seen[nodes[i]["topic"]], -scores[i], ids[i])
            why = "主题探索"
        else:
            key = lambda i: (-scores[i], ids[i])
            why = "偏好预测" if trained else "问题匹配"
        idx = min(pool, key=key)
        pool.remove(idx)
        seen[nodes[idx]["topic"]] += 1
        queue.append({"pmid": ids[idx], "reason": why})
    nodes.sort(key=lambda n: (n["year"] or "9999", n["pmid"]))
    return {
        "nodes": nodes,
        "edges": edges,
        "queue": queue,
        "trained": trained,
        "topics": topics,
        "foundations": [
            {"pmid": i, "count": n, "in_project": i in known}
            for i, n in counts.most_common(12)
            if n >= 2
        ],
    }
