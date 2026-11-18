import numpy as np
import itertools
import random
from pyDOE2 import pbdesign


def random_allocation(num_of_subjects, num_of_experiments):
    """Return an n-by-K matrix of independent random -1/+1 assignments."""
    treat_cont = np.array([-1.0, 1.0])

    allocation = np.random.choice(treat_cont, size=(num_of_subjects, num_of_experiments))

    return allocation


def random_force_balance_orthogonal(num_of_subjects, num_of_experiments):
    """Return balanced, pairwise orthogonal allocations.

    num_of_subjects must be a multiple of 2**num_of_experiments."""
    control_treat = [-1, 1]
    allocation_groups = list(itertools.product(control_treat, repeat=num_of_experiments))

    X = np.zeros((num_of_subjects, num_of_experiments))

    num_of_allocation_group = 2 ** (num_of_experiments)
    c = round(num_of_subjects / num_of_allocation_group)

    randomized_subject_list = random.sample([i for i in range(num_of_subjects)], k=num_of_subjects)

    for i in range(num_of_allocation_group):
        alloc_group_i = allocation_groups[i]
        for j in range(c):
            subject_index = i * c + j
            subject = randomized_subject_list[subject_index]
            for k in range(num_of_experiments):
                X[subject, k] = alloc_group_i[k]

    return X


def random_pb(num_of_subjects, num_of_experiments):
    """Return randomized rows of a Plackett-Burman design.

    Balance and orthogonality hold when n is a multiple of the PB row count."""
    plackett_burman = pbdesign(num_of_experiments)

    pb_len = len(plackett_burman)

    X = np.zeros((num_of_subjects, num_of_experiments))

    randomized_subject_list = random.sample([i for i in range(num_of_subjects)], k=num_of_subjects)

    for i in range(num_of_subjects):
        pb_row_mod = plackett_burman[i % pb_len]
        for j in range(num_of_experiments):
            subject = randomized_subject_list[i]
            X[subject, j] = pb_row_mod[j]

    return X
