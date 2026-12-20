// Split the search by exact movement support before branching on new poses.
// The zero vector is central in each symmetric lexicographic domain.
int used = 0;
int undecided = -1;
for (int j : {1,9,11,6,10,3,4,0,14,13,8,2,5,7,12}) {
    auto &d = s.domains[j];
    if (!d.has(choices[j].size() / 2)) ++used;
    else if (d.count > 1 && undecided < 0) undecided = j;
}
if (used > movement_limit) return false;
if (undecided >= 0) {
    const int pivot = choices[undecided].size() / 2;
    State keep = s;
    keep.domains[undecided] = Domain{};
    keep.domains[undecided].add(pivot);
    if (visit(keep, 1 << undecided)) return true;
    if (used == movement_limit) return false;
    s.domains[undecided].erase(pivot);
    return visit(s, 1 << undecided);
}
