'''Convection: mixing of statically unstable layers of air.'''
import numpy as np

from claude_constants import SPEC_GAS_CONST, SPEC_HC_DRY_AIR


def convective_adjustment(atmosphere):
    '''dry convective adjustment (Manabe and Strickler, 1964).
    Heating from below makes the lowest layers statically unstable
    (potential temperature decreasing with height). Real convection
    overturns these in hours, on scales far smaller than a pixel, which
    the model cannot represent, so instead any unstable layers are mixed
    to a common potential temperature, conserving their heat content.

    Mixing conserves sum(mass*T) = sum(mass*exner*theta), where each
    layer's mass is proportional to its thickness, so a mixed group of
    layers takes the mean theta weighted by w = thickness*exner. The
    result is the closest stable profile with the same heat content, and
    for each layer k it has a direct formula: the largest, over layers
    i <= k, of the smallest, over layers j >= k, of the weighted mean
    theta of layers i to j. This is calculated for all unstable columns
    at once.'''

    kappa = SPEC_GAS_CONST/SPEC_HC_DRY_AIR
    air_temp = atmosphere.pixel_fields.air_temp

    # potential temperature, relative to the surface pressure, is T / sigma^kappa
    exner = atmosphere.levels**kappa
    weight = atmosphere.layer_thickness*exner
    theta = air_temp/exner

    # only columns with an unstable layer need adjusting
    unstable = np.any(np.diff(theta, axis=1) < 0, axis=1)
    if not np.any(unstable):
        return
    theta = theta[unstable]

    # weighted mean theta of layers i to j (inclusive), from running sums
    n = atmosphere.n_levels
    weighted_sum = np.concatenate((np.zeros((len(theta), 1)), np.cumsum(weight*theta, axis=1)), axis=1)
    total_weight = np.concatenate(([0.0], np.cumsum(weight)))
    i, j = np.triu_indices(n)
    mean = np.full((len(theta), n, n), np.inf)     # mean[:, i, j], only for i <= j
    mean[:, i, j] = (weighted_sum[:, j+1] - weighted_sum[:, i]) / (total_weight[j+1] - total_weight[i])

    # smallest over j >= k, for each i and k (k >= i), then largest over i <= k
    smallest_above = np.minimum.accumulate(mean[:, :, ::-1], axis=2)[:, :, ::-1]
    below_diagonal = np.tril_indices(n, -1)          # i > k: not allowed
    smallest_above[:, below_diagonal[0], below_diagonal[1]] = -np.inf
    adjusted_theta = np.max(smallest_above, axis=1)

    air_temp[unstable] = adjusted_theta*exner
