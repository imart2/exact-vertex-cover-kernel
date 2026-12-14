"""Exact minimum vertex cover solver (Python 3.13, standard library only).

Reads a batch of undirected graphs from the only file in /input and writes
the exact minimum vertex cover size of each graph, one integer per line,
to /output/<id>.out.  Least CPU time wins, so the solver is a hybrid
chosen per connected component:

* A minimum vertex cover is the complement of a maximum independent set
  (alpha), so every routine below computes alpha and the answer is
  ``n - alpha``.
* Bipartite components are solved exactly by Koenig's theorem: alpha is
  the component size minus a maximum matching (Kuhn augmenting paths).
* Medium and dense components use a Tomita-style maximum-clique
  branch-and-bound on the complement graph, with a greedy colouring
  bound and a greedy clique as the starting incumbent.  Vertices are
  relabelled by increasing degree first (decreasing degree in the
  complement), which makes the colouring bound much tighter on the
  sparse-to-medium graphs that dominate the test pack; very dense
  components skip the relabelling because it costs more than it saves.
* Sparse components use branch-and-reduce on the independent set:
  vertices of degree at most one are always taken (with their sole
  neighbour excluded), otherwise branch on a vertex of maximum degree,
  taking it or leaving it.

Adjacency is one Python int bitmask per vertex, so neighbour sets,
degrees (``int.bit_count``) and induced subgraphs are single machine
operations.  Duplicate edge lines are harmless: setting a bit twice
changes nothing.

Run locally (grading always uses the /input file, this is a fallback):

    python3 main.py < case.in
"""

import os

BITS = [1 << i for i in range(64)]


def mis_alpha(adj, mask):
    """Maximum independent set size of the induced subgraph ``mask``.

    Branch-and-reduce: take every vertex of degree <= 1 (an isolated
    vertex is always in some maximum independent set, and so is a leaf),
    otherwise branch on a maximum-degree vertex.
    """

    def rec(mask):
        taken = 0
        while True:
            rest = mask
            branch_vertex = -1
            branch_degree = -1
            leaf = None
            while rest:
                bit = rest & -rest
                vertex = bit.bit_length() - 1
                rest ^= bit
                neighbours = adj[vertex] & mask
                degree = neighbours.bit_count()
                if degree <= 1:
                    leaf = (bit, neighbours)
                    break
                if degree > branch_degree:
                    branch_degree = degree
                    branch_vertex = vertex
            if leaf is None:
                if not mask:
                    return taken
                break
            taken += 1
            mask &= ~(leaf[0] | leaf[1])
            if not mask:
                return taken
        bit = 1 << branch_vertex
        with_vertex = rec(mask & ~(bit | adj[branch_vertex])) + 1
        without_vertex = rec(mask & ~bit)
        return taken + (with_vertex if with_vertex > without_vertex
                        else without_vertex)

    return rec(mask)


def mcq_alpha(adj, mask, relabel):
    """Maximum independent set size via maximum clique on the complement.

    Tomita branch-and-bound: a greedy colouring of the complement graph
    bounds how large a clique below each vertex can still grow, and a
    greedy clique seeds the incumbent so weak branches prune at once.
    With ``relabel`` the vertices are first renumbered by increasing
    degree in the original graph, so the colouring meets the
    highest-degree complement vertices first.
    """
    vertices = []
    rest = mask
    while rest:
        bit = rest & -rest
        vertices.append(bit.bit_length() - 1)
        rest ^= bit
    size = len(vertices)
    if size == 0:
        return 0

    if relabel:
        vertices.sort(key=lambda v: (adj[v] & mask).bit_count())
        position = {v: i for i, v in enumerate(vertices)}
        full = (1 << size) - 1
        complement = []
        for i, vertex in enumerate(vertices):
            neighbours = full ^ (1 << i)
            rest = adj[vertex] & mask
            while rest:
                bit = rest & -rest
                neighbours ^= 1 << position[bit.bit_length() - 1]
                rest ^= bit
            complement.append(neighbours)
        start_mask = full
        # Greedy clique incumbent: vertices are already in the order a
        # minimum-degree greedy independent set would take them.
        candidates = full
        best = 0
        while candidates:
            bit = candidates & -candidates
            best += 1
            candidates &= complement[bit.bit_length() - 1]
    else:
        complement = [mask ^ adj[v] ^ (1 << v) if (mask >> v) & 1 else 0
                      for v in range(len(adj))]
        start_mask = mask
        # Greedy independent set incumbent, lowest degree first.
        blocked = 0
        best = 0
        for vertex in sorted(vertices,
                             key=lambda v: (adj[v] & mask).bit_count()):
            if not (blocked >> vertex) & 1:
                best += 1
                blocked |= adj[vertex] | (1 << vertex)

    def colour_sort(candidates):
        """Greedy colouring: vertices grouped by colour, colours rising."""
        ordered = []
        colours = []
        colour = 0
        uncoloured = candidates
        while uncoloured:
            colour += 1
            available = uncoloured
            while available:
                bit = available & -available
                vertex = bit.bit_length() - 1
                ordered.append(vertex)
                colours.append(colour)
                uncoloured ^= bit
                available &= ~bit
                available &= ~complement[vertex]
        return ordered, colours

    def expand(depth, ordered, colours):
        nonlocal best
        complement_local = complement
        bits_local = BITS
        for i in range(len(ordered) - 1, -1, -1):
            if depth + colours[i] <= best:
                return
            vertex = ordered[i]
            neighbours = complement_local[vertex]
            new_candidates = 0
            for j in range(i):
                other = ordered[j]
                if neighbours & bits_local[other]:
                    new_candidates |= bits_local[other]
            if new_candidates:
                new_ordered, new_colours = colour_sort(new_candidates)
                expand(depth + 1, new_ordered, new_colours)
            elif depth + 1 > best:
                best = depth + 1

    ordered, colours = colour_sort(start_mask)
    if colours[-1] > best:
        expand(0, ordered, colours)
    return best


def bipartite_alpha(adj, component):
    """Alpha of ``component`` if it is bipartite, else ``None``.

    Colour layers are expanded with bitmask unions; a neighbour landing
    in its own colour proves an odd cycle.  For a bipartite component
    Koenig's theorem gives alpha = size - maximum matching, and the
    matching is found with Kuhn augmenting paths, shortest side first
    by degree.
    """
    colour_a = 0
    colour_b = 0
    unvisited = component
    while unvisited:
        seed = unvisited & -unvisited
        frontier = seed
        colour_a |= seed
        unvisited ^= seed
        side = 0
        while frontier:
            neighbours = 0
            rest = frontier
            while rest:
                bit = rest & -rest
                neighbours |= adj[bit.bit_length() - 1]
                rest ^= bit
            neighbours &= component
            if side == 0:
                if neighbours & colour_a:
                    return None
                frontier = neighbours & unvisited
                colour_b |= frontier
            else:
                if neighbours & colour_b:
                    return None
                frontier = neighbours & unvisited
                colour_a |= frontier
            unvisited &= ~frontier
            side ^= 1

    matched_to = {}

    def augment(vertex, seen):
        neighbours = adj[vertex] & colour_b
        while neighbours:
            bit = neighbours & -neighbours
            other = bit.bit_length() - 1
            neighbours ^= bit
            if other in seen:
                continue
            seen.add(other)
            if other not in matched_to or augment(matched_to[other], seen):
                matched_to[other] = vertex
                return True
        return False

    left = []
    rest = colour_a
    while rest:
        bit = rest & -rest
        left.append(bit.bit_length() - 1)
        rest ^= bit
    left.sort(key=lambda v: (adj[v] & colour_b).bit_count())
    matching = 0
    for vertex in left:
        if augment(vertex, set()):
            matching += 1
    return component.bit_count() - matching


def graph_alpha(n, adj):
    """Maximum independent set size, summed over connected components."""
    remaining = (1 << n) - 1
    alpha = 0
    while remaining:
        seed = remaining & -remaining
        component = seed
        frontier = seed
        rest = remaining ^ seed
        while frontier:
            neighbours = 0
            scan = frontier
            while scan:
                bit = scan & -scan
                neighbours |= adj[bit.bit_length() - 1]
                scan ^= bit
            frontier = neighbours & rest
            component |= frontier
            rest &= ~frontier
        remaining = rest

        size = component.bit_count()
        if size == 1:
            alpha += 1
            continue
        degree_sum = 0
        min_degree = size
        scan = component
        while scan:
            bit = scan & -scan
            degree = (adj[bit.bit_length() - 1] & component).bit_count()
            degree_sum += degree
            if degree < min_degree:
                min_degree = degree
            scan ^= bit
        average_degree = degree_sum / size

        # Trees and near-trees are cheaper by leaf reduction than by a
        # matching, so only test bipartiteness when it can pay off.
        if min_degree >= 2 or average_degree > 2.2:
            result = bipartite_alpha(adj, component)
            if result is not None:
                alpha += result
                continue
        if average_degree >= 12:
            alpha += mcq_alpha(adj, component, relabel=False)
        elif average_degree >= 4.5 or (min_degree >= 3 and size >= 20):
            alpha += mcq_alpha(adj, component, relabel=True)
        else:
            alpha += mis_alpha(adj, component)
    return alpha


def solve(data):
    numbers = list(map(int, data.split()))
    if not numbers:
        return ""
    index = 1
    answers = []
    for _ in range(numbers[0]):
        n = numbers[index]
        m = numbers[index + 1]
        index += 2
        adj = [0] * n
        for _ in range(m):
            u = numbers[index]
            v = numbers[index + 1]
            index += 2
            adj[u] |= 1 << v
            adj[v] |= 1 << u
        answers.append(str(n - graph_alpha(n, adj)))
    return "\n".join(answers) + "\n"


def main():
    names = []
    if os.path.isdir("/input"):
        names = [name for name in os.listdir("/input")
                 if os.path.isfile(os.path.join("/input", name))]
    if names:
        name = names[0]
        with open(os.path.join("/input", name), "rb") as handle:
            data = handle.read()
        stem = name[:-3] if name.endswith(".in") else name
        os.makedirs("/output", exist_ok=True)
        with open(os.path.join("/output", stem + ".out"), "w") as handle:
            handle.write(solve(data))
    else:
        # Local runs only: in grading /input always holds the case file.
        import sys
        sys.stdout.write(solve(sys.stdin.buffer.read()))


if __name__ == "__main__":
    main()
