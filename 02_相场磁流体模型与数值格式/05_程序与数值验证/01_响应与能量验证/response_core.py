"""Shared prototype kernel for local physical-response elimination.

The supplied response_inverse must be assembled from pointwise/cellwise blocks.
This routine never computes an inverse of a globally coupled response field.
"""
import numpy as np


def advance_response(velocity_in, response_in, velocity_predictor, response_predictor,
                     velocity_operator, force, coupling, response_inverse,
                     shift, source, dt, backward_euler=False, velocity_source=None):
    rate = (1 if backward_euler else 2)/dt
    rhs_response = rate*response_in+shift*response_predictor+source
    velocity_matrix = ((rate+shift)*np.eye(len(velocity_in))+velocity_operator
                       +force @ (response_inverse @ coupling))
    rhs_velocity = (rate*velocity_in+shift*velocity_predictor
                    +force @ (response_inverse @ rhs_response))
    if velocity_source is not None:
        rhs_velocity = rhs_velocity+velocity_source
    velocity_stage = np.linalg.solve(velocity_matrix, rhs_velocity)
    response_stage = response_inverse @ (rhs_response-coupling @ velocity_stage)
    if backward_euler:
        velocity_out, response_out = velocity_stage, response_stage
    else:
        velocity_out = 2*velocity_stage-velocity_in
        response_out = 2*response_stage-response_in
    return velocity_stage, response_stage, velocity_out, response_out, velocity_matrix
