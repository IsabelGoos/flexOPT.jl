"""
    build_truth_vector(nuflux, nuprobs, anuprobs) -> Vector{Float64}

Build the flattened true tensor that the detector response matrix is applied to.

# Inputs
- `nuflux`: atmospheric fluxes with fields `νe`, `νμ`, `antiνe`, `antiνμ`, all
  of the same size `(n1, n2)`. The second axis is split into an up-going half
  (first `n_up` entries) and a down-going half (the rest).
- `nuprobs`, `anuprobs`: oscillation probabilities, indexed
  `[:, :, initial flavour, final flavour]` with 1 = e, 2 = μ, 3 = τ. Their
  second axis has `n_up` entries and must match the up-going half of the flux.

Up-going entries are oscillated; down-going entries keep the unoscillated flux,
and there is no down-going ντ.

# Output
`vec` of an `(n1, n2, 6, 2)` array. Particle order is (ν̄τ, ν̄μ, ν̄e, νe, νμ, ντ)
and interaction order is (1 = NC, 2 = CC). Its length must equal the number of
columns of the response matrix.
"""
function build_truth_vector(nuflux, nuprobs, anuprobs)

    # Fluxes at production, before oscillation
    flux_νe, flux_νμ   = nuflux.νe, nuflux.νμ
    flux_aνe, flux_aνμ = nuflux.antiνe, nuflux.antiνμ

    # Sizes of the two flux axes (as stored) and the number of oscillated entries
    nE, ncos = size(flux_νe)
    n_up     = size(nuprobs, 2)

    # Split the second axis: first n_up entries are oscillated, the rest are not
    up, down = 1:n_up, (n_up + 1):ncos

    # Atmospheric flux has no ντ, so the unoscillated ντ part is zero
    flux_τ_down = zeros(nE, length(down))

    # Charged current: flux of each final flavour at the detector.
    # For final flavour f, P[:, :, i, f] is the probability i -> f, summed over
    # the initial flavours e and μ.
    nue_CC = incoming_flux(flux_νe, flux_νμ, up, nuprobs[:, :, 1, 1], nuprobs[:, :, 2, 1], flux_νe[:, down])
    nuμ_CC = incoming_flux(flux_νe, flux_νμ, up, nuprobs[:, :, 1, 2], nuprobs[:, :, 2, 2], flux_νμ[:, down])
    nuτ_CC = incoming_flux(flux_νe, flux_νμ, up, nuprobs[:, :, 1, 3], nuprobs[:, :, 2, 3], flux_τ_down)

    # Same for antineutrinos
    anue_CC = incoming_flux(flux_aνe, flux_aνμ, up, anuprobs[:, :, 1, 1], anuprobs[:, :, 2, 1], flux_aνe[:, down])
    anuμ_CC = incoming_flux(flux_aνe, flux_aνμ, up, anuprobs[:, :, 1, 2], anuprobs[:, :, 2, 2], flux_aνμ[:, down])
    anuτ_CC = incoming_flux(flux_aνe, flux_aνμ, up, anuprobs[:, :, 1, 3], anuprobs[:, :, 2, 3], flux_τ_down)

    # Neutral current (no oscillation effect, summed over flavours)
    nu_NC  = flux_νe  .+ flux_νμ
    anu_NC = flux_aνe .+ flux_aνμ

    # True tensor: (axis 1, axis 2, particle, interaction), filled with the arrays above
    truth_4d = zeros(Float64, nE, ncos, 6, 2)

    # CC (interaction index 2). Particle index: (anutau, anumu, anue, nue, numu, nutau)
    for (i, A) in enumerate((anuτ_CC, anuμ_CC, anue_CC, nue_CC, nuμ_CC, nuτ_CC))
        truth_4d[:, :, i, 2] = A
    end

    # NC (interaction index 1): only the antineutrino (2) and neutrino (5) slots are used
    truth_4d[:, :, 2, 1] = anu_NC
    truth_4d[:, :, 5, 1] = nu_NC

    # Flatten to the vector that the response matrix multiplies
    return vec(truth_4d)
end


"""
    incoming_flux(flux_e, flux_μ, up_going, Posc_e, Posc_μ, flux_down)

Flux of one final flavour at the detector, along the second axis:

- `up_going` entries: `Φ_e · P(e → f) + Φ_μ · P(μ → f)`, using the oscillation
  probabilities `Posc_e` and `Posc_μ`
- remaining entries: `flux_down`, which is not oscillated

`flux_e` and `flux_μ` are the production fluxes, `up_going` is the range of
the oscillated entries, and `flux_down` has the same first-axis size as the
fluxes. Returns an array of the same size as `flux_e`.
"""
function incoming_flux(flux_e, flux_μ, up_going, Posc_e, Posc_μ, flux_down)
    # Oscillated part (element-wise), then the unoscillated part appended after it
    return hcat(flux_e[:, up_going] .* Posc_e .+ flux_μ[:, up_going] .* Posc_μ, flux_down)
end