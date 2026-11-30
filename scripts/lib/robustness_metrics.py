#!/usr/bin/env python3
"""Average precision and AUROC without external dependencies."""

from __future__ import annotations

import math


def _validate(labels: list[int], scores: list[float]) -> tuple[int, int]:
    # AP/AUROC need both classes.
    if len(labels) != len(scores) or not labels:
        raise ValueError("labels and scores must be non-empty and have equal length")
    if any(label not in (0, 1) for label in labels):
        raise ValueError("labels must be binary")
    if any(not math.isfinite(score) for score in scores):
        raise ValueError("scores must be finite")
    positives = sum(labels)
    negatives = len(labels) - positives
    if positives == 0 or negatives == 0:
        raise ValueError("both classes are required")
    return positives, negatives


def average_precision(labels: list[int], scores: list[float]) -> float:
    """Area under the right-continuous precision-recall staircase."""
    positives, _ = _validate(labels, scores)
    ordered = sorted(zip(scores, labels), key=lambda item: item[0], reverse=True)
    true_positives = 0
    false_positives = 0
    prior_recall = 0.0
    area = 0.0
    index = 0
    while index < len(ordered):
        # Tied scores enter together, so their order cannot inflate AP.
        score = ordered[index][0]
        while index < len(ordered) and ordered[index][0] == score:
            if ordered[index][1]:
                true_positives += 1
            else:
                false_positives += 1
            index += 1
        recall = true_positives / positives
        precision = true_positives / (true_positives + false_positives)
        area += (recall - prior_recall) * precision
        prior_recall = recall
    return area


def auroc(labels: list[int], scores: list[float]) -> float:
    # Probability that a positive outranks a negative; ties count half.
    positives, negatives = _validate(labels, scores)
    ordered = sorted(zip(scores, labels), key=lambda item: item[0])
    rank_sum = 0.0
    rank = 1
    index = 0
    while index < len(ordered):
        end = index + 1
        while end < len(ordered) and ordered[end][0] == ordered[index][0]:
            end += 1
        average_rank = (rank + (rank + end - index - 1)) / 2
        rank_sum += average_rank * sum(label for _, label in ordered[index:end])
        rank += end - index
        index = end
    return (rank_sum - positives * (positives + 1) / 2) / (positives * negatives)
