"""Count available call matches by outcome before gene mapping or site scoring."""

from .. import check


def by_outcome(parts):
    parts = tuple(parts)
    pos = sum(p.classified_one for p in parts)
    found = sum(p.matched_one for p in parts)
    neg = sum(p.known for p in parts)-pos
    other = sum(p.eligible for p in parts)-found
    check(0 <= found <= pos and 0 <= other <= neg, "Call matching counts disagree")
    return dict(positive_known=pos, positive_matched=found, negative_known=neg, negative_matched=other)


def audit(profiles):
    return {k:by_outcome(v.values()) for k,v in profiles.items()}
