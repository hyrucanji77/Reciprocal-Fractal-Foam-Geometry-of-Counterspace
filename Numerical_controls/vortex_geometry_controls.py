#!/usr/bin/env python3
"""Reproduce prescribed filament kinematics, orientation moments, and energy identities."""

import argparse
import csv
from pathlib import Path

import numpy as np


VOLUME = 64.0  # side-four observation box in length units
CIRCULATION = 1.0  # prescribed units of length squared / time


def scalar_products(left, right):
    return np.sum(left * right, axis=-1)


def polygon_geometry(nodes):
    edges = np.roll(nodes, -1, axis=0) - nodes
    lengths = np.linalg.norm(edges, axis=1)
    tangents = edges / lengths[:, None]
    weights = 0.5 * (lengths + np.roll(lengths, 1))
    mids = nodes + 0.5 * edges
    return edges, lengths, tangents, weights, mids


def closed_circle(node_count):
    """Linearly interpolated circle, exact edge stretching and its summation by parts."""
    phi = 2.0 * np.pi * np.arange(node_count) / node_count
    nodes = np.column_stack((np.cos(phi), np.sin(phi), np.zeros_like(phi)))
    velocity = nodes * np.array([2.0, 0.0, -2.0])
    _, lengths, tangents, weights, _ = polygon_geometry(nodes)
    curvature = (tangents - np.roll(tangents, 1, axis=0)) / weights[:, None]
    boost = np.array([0.5, 0.0, 0.25])

    def diagnostics(field):
        differences = np.roll(field, -1, axis=0) - field
        edge_strain = scalar_products(tangents, differences) / lengths
        local_curvature_rate = -scalar_products(curvature, field)
        return edge_strain, local_curvature_rate

    sigma, curvature_rate = diagnostics(velocity)
    shifted_sigma, shifted_curvature_rate = diagnostics(velocity + boost)
    edge_rate = np.dot(lengths, sigma) / VOLUME
    nodal_rate = np.dot(weights, curvature_rate) / VOLUME
    exact_rate = 2.0 * np.pi / VOLUME
    polygon_target = 2.0 * node_count * np.sin(np.pi / node_count) / VOLUME
    return {
        'nodes': node_count,
        'edge_rate': edge_rate,
        'nodal_rate': nodal_rate,
        'continuum_rate': exact_rate,
        'abs_continuum_error': abs(edge_rate - exact_rate),
        'abs_polygon_error': abs(edge_rate - polygon_target),
        'abs_edge_nodal_residual': abs(edge_rate - nodal_rate),
        'max_local_strain_shift': np.max(np.abs(shifted_sigma - sigma)),
        'max_local_curvature_shift': np.max(np.abs(shifted_curvature_rate - curvature_rate)),
        'abs_nodal_rate_shift': abs(np.dot(weights, shifted_curvature_rate) / VOLUME - nodal_rate),
    }


def orientation_samples(aligned):
    """Exact second-moment quadrature, not an ensemble of transported filaments."""
    axes = np.vstack((np.eye(3), -np.eye(3)))
    rates = []
    tangents = []
    conditional_moment_errors = []
    conditional_means = []
    # n and -n generate the same strain. Their tangent second moments are identical.
    for normal in axes:
        strain = (3.0 * np.outer(normal, normal) - np.eye(3)) / 2.0
        directions = [normal] if aligned else axes
        values = np.array([t @ strain @ t for t in directions])
        rates.extend(values)
        tangents.extend(directions)
        conditional_means.append(np.mean(values))
        moments = np.einsum('ni,nj->ij', directions, directions) / len(directions)
        conditional_moment_errors.append(np.max(np.abs(moments - np.eye(3) / 3.0)))
    marginal = np.einsum('ni,nj->ij', tangents, tangents) / len(tangents)
    return {
        'ensemble': 'aligned' if aligned else 'independent',
        'weighted_pairs': len(rates),
        'mean_strain': np.mean(rates),
        'max_abs_conditional_mean': np.max(np.abs(conditional_means)),
        'max_conditional_moment_error_from_I_over_3': max(conditional_moment_errors),
        'max_marginal_moment_error_from_I_over_3': np.max(np.abs(marginal - np.eye(3) / 3.0)),
    }


def softened_wire(nodes, smoothing_radius):
    """Free-space midpoint energy, including self terms, and the full nodal gradient."""
    edges, _, _, _, mids = polygon_geometry(nodes)
    separation = mids[:, None, :] - mids[None, :, :]
    kernel = (scalar_products(separation, separation) + smoothing_radius ** 2) ** (-0.5)
    prefactor = CIRCULATION ** 2 / (8.0 * np.pi * VOLUME)
    edge_dots = edges @ edges.T
    energy = prefactor * np.sum(edge_dots * kernel)
    edge_partial = 2.0 * prefactor * (kernel @ edges)
    midpoint_partial = -2.0 * prefactor * np.einsum('ij,ijk->ik', edge_dots * kernel ** 3, separation)
    gradient = np.roll(edge_partial, 1, axis=0) - edge_partial
    gradient += 0.5 * (midpoint_partial + np.roll(midpoint_partial, 1, axis=0))
    return energy, gradient


def complex_step_gradient(nodes, smoothing_radius):
    """Differentiate an independent holomorphic evaluation of the energy in every coordinate."""
    result = np.zeros_like(nodes)
    step = 1.e-25
    for coordinate in np.ndindex(nodes.shape):
        perturbed = nodes.astype(complex)
        perturbed[coordinate] += 1j * step
        successors = np.roll(perturbed, -1, axis=0)
        chords = successors - perturbed
        midpoints = (successors + perturbed) / 2.0
        distances = midpoints[:, None, :] - midpoints[None, :, :]
        denominator = np.sqrt(np.sum(distances ** 2, axis=2) + smoothing_radius ** 2)
        energy = (CIRCULATION ** 2 / (8.0 * np.pi * VOLUME)) * np.sum((chords @ chords.T) / denominator)
        result[coordinate] = energy.imag / step
    return result


def wire_work(node_count):
    phi = 2.0 * np.pi * np.arange(node_count) / node_count
    radial = 1.0 + 0.17 * np.cos(2.0 * phi + 0.41) + 0.09 * np.sin(3.0 * phi)
    nodes = np.column_stack((radial * np.cos(phi), radial * np.sin(phi),
                             0.27 * np.sin(2.0 * phi) + 0.12 * np.cos(3.0 * phi - 0.23)))
    _, lengths, tangents, weights, _ = polygon_geometry(nodes)
    nodal_tangents = tangents + np.roll(tangents, 1, axis=0)
    nodal_tangents /= np.linalg.norm(nodal_tangents, axis=1)[:, None]

    def skew_transport(gradient):
        return -(VOLUME / CIRCULATION) * np.cross(nodal_tangents, gradient) / weights[:, None]

    radius_a, radius_b = 0.12, 0.65
    energy, gradient = softened_wire(nodes, radius_a)
    energy_b, gradient_b = softened_wire(nodes, radius_b)
    complement = gradient - gradient_b
    ideal_work = np.sum(scalar_products(gradient, skew_transport(gradient)))
    transfer_to_b = np.sum(scalar_products(gradient_b, skew_transport(complement)))
    transfer_from_b = np.sum(scalar_products(complement, skew_transport(gradient_b)))
    # Independent check of first variation in a fixed nonrigid direction.
    direction = np.column_stack((np.cos(phi), 0.3 * np.sin(phi), 0.4 * np.sin(2.0 * phi)))
    step = 1.e-5
    finite_difference = (softened_wire(nodes + step * direction, radius_a)[0] -
                         softened_wire(nodes - step * direction, radius_a)[0]) / (2.0 * step)
    analytic_derivative = np.sum(scalar_products(gradient, direction))
    gradient_error = ''
    if node_count == 24:
        independent = complex_step_gradient(nodes, radius_a)
        gradient_error = np.linalg.norm(gradient - independent) / np.linalg.norm(gradient)
    return {
        'nodes': node_count, 'max_edge_length': np.max(lengths), 'energy_a': energy, 'energy_b': energy_b,
        'directional_derivative': analytic_derivative, 'centered_difference': finite_difference,
        'relative_derivative_error': abs(finite_difference - analytic_derivative) / abs(analytic_derivative),
        'relative_complex_step_gradient_error': gradient_error,
        'ideal_self_work': ideal_work, 'transfer_to_b': transfer_to_b, 'transfer_from_b': transfer_from_b,
        'abs_pair_residual': abs(transfer_to_b + transfer_from_b),
    }


def write_table(path, rows):
    with path.open('w', newline='', encoding='utf-8') as stream:
        writer = csv.DictWriter(stream, fieldnames=rows[0].keys(), lineterminator='\n')
        writer.writeheader()
        writer.writerows(rows)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--output', type=Path, default=Path(__file__).resolve().parent / 'data')
    output = parser.parse_args().output
    circles = [closed_circle(n) for n in (16, 32, 64, 128, 256)]
    for row, previous in zip(circles, [None] + circles[:-1]):
        row['observed_order'] = '' if previous is None else np.log2(previous['abs_continuum_error'] /
                                                                     row['abs_continuum_error'])
    orientations = [orientation_samples(False), orientation_samples(True)]
    wires = [wire_work(n) for n in (24, 48, 96, 192)]
    # Failure tolerances allow for differences in standard floating-point reductions.
    if not all(r['abs_polygon_error'] < 1.e-13 and r['abs_edge_nodal_residual'] < 1.e-13 and
               r['max_local_strain_shift'] < 1.e-11 and abs(r['max_local_curvature_shift'] - 0.5) < 1.e-10 and
               r['abs_nodal_rate_shift'] < 1.e-13 for r in circles):
        raise ValueError('polygon geometry or boost diagnostic failed')
    if any(abs(r['observed_order'] - 2.0) > 0.01 for r in circles[1:]):
        raise ValueError('polygon convergence failed')
    if (abs(orientations[0]['max_abs_conditional_mean']) > 1.e-14 or
            abs(orientations[1]['mean_strain'] - 1.0) > 1.e-14 or
            any(r['max_marginal_moment_error_from_I_over_3'] > 1.e-14 for r in orientations)):
        raise ValueError('orientation second-moment targets failed')
    if not all(abs(r['ideal_self_work']) < 1.e-14 and r['abs_pair_residual'] < 1.e-14 and
               abs(r['transfer_to_b']) > 1.e-10 and r['relative_derivative_error'] < 1.e-7 for r in wires):
        raise ValueError('skew energy identity or finite-difference check failed')
    if wires[0]['relative_complex_step_gradient_error'] > 1.e-12:
        raise ValueError('coarse-grid nodal gradient failed independent differentiation')
    output.mkdir(parents=True, exist_ok=True)
    write_table(output / 'circle_production.csv', circles)
    write_table(output / 'orientation_moments.csv', orientations)
    write_table(output / 'wire_energy.csv', wires)


if __name__ == '__main__':
    main()
