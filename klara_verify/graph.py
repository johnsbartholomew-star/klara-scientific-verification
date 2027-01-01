"""Grounded support for ORs of ANDs. Pure cycles cannot support themselves."""

from collections import defaultdict, deque

from .core import CheckError, array, digest, fields, identifier, require


def _index(graph):
    fields(graph, "kind", "nodes")
    require(graph["kind"] == "map-v1", "kind", "Expected map-v1")
    records = array(graph["nodes"])
    require(0 < len(records) <= 10000, "size", "Expected 1 to 10,000 nodes")
    nodes = {}
    needs = defaultdict(list)
    remaining = {}
    edges = 0
    for node in records:
        require(type(node) is dict, "node", "Expected a node object")
        fields(node, "id", "label", "given" if "given" in node else "routes")
        key = identifier(node["id"])
        require(key not in nodes, "duplicate_node", f"Repeated node {key}")
        label = node["label"]
        require(type(label) is str and 0 < len(label.strip()) <= len(label) <= 160
                and label.isprintable(), "label", "Expected a short printable label")
        nodes[key] = node
        if "given" in node:
            require(type(node["given"]) is bool, "premise", "Premise state must be boolean")
            continue
        require(array(node["routes"]), "empty", "A conclusion needs a route")
        for i, route in enumerate(node["routes"]):
            require(array(route), "empty", "Every route needs a prerequisite")
            unique = {identifier(k) for k in route}
            require(len(unique) == len(route), "duplicate_edge", "Repeated prerequisite")
            remaining[key, i] = len(route)
            for ref in route:
                needs[ref].append((key, i))
            edges += len(route)
            if edges > 80000:
                raise CheckError("edge_limit", "Too many prerequisites", "unsupported")
    require(needs.keys() <= nodes.keys(), "reference", "Unknown prerequisite")
    return nodes, needs, remaining


def _ground(nodes, needs, initial, excluded):
    left = initial.copy()
    queue = deque(k for k in nodes if nodes[k].get("given") and k not in excluded)
    supported = dict.fromkeys(queue)
    while queue:
        for key, i in needs[queue.popleft()]:
            left[key, i] -= 1
            if not left[key, i] and key not in supported and key not in excluded:
                supported[key] = i
                queue.append(key)
    return supported


def impact(graph, without=()):
    """Report one grounded witness route per conclusion, plus losses from baseline."""
    nodes, needs, initial = _index(graph)
    require(isinstance(without, (list, tuple, set, frozenset)), "excluded", "Supply a list of IDs")
    excluded = {identifier(k) for k in without}
    require(excluded <= nodes.keys(), "unknown_node", "Cannot withdraw an unknown ID")
    base = _ground(nodes, needs, initial, set())
    active = _ground(nodes, needs, initial, excluded)
    return dict(status="analyzed", map_sha256=digest(graph), withdrawn=sorted(excluded),
                supported=sorted(active), unsupported=sorted(nodes.keys() - active.keys() - excluded),
                review=sorted(base.keys() - active.keys() - excluded),
                rerouted=sorted(k for k in active if active[k] != base[k]),
                witness={k: nodes[k]["routes"][i] for k, i in active.items() if i is not None})
