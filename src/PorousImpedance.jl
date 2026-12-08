"""Radial transmission-line model adapted from Kapate et al. (2026), Fig. 4."""
module PorousImpedance

export impedance

"""
    impedance(omega, concentration; shells=10_000)

Evaluate Z in Ω cm² at angular frequencies in rad/s. Concentration is the
nominal LiPF₆ concentration in mol/L. The complex convention is s = +iω.
"""
function impedance(omega, concentration; shells=10_000)
    shells > 0 || throw(ArgumentError("shell count must be positive"))
    isfinite(concentration) && concentration > 0 ||
        throw(ArgumentError("concentration must be positive and finite"))
    all(w -> isfinite(w) && w > 0, omega) ||
        throw(ArgumentError("angular frequencies must be positive and finite"))

    gas, temperature, faraday = 8.3144598, 298, 96485.3321
    radius, porosity = 8e-6, 0.005
    c = concentration
    polynomial = -8.2488 + 0.053248 * temperature - 0.000029871 * temperature^2 +
                 0.26235 * c - 0.0093063 * c * temperature +
                 0.000008069 * c * temperature^2 +
                 0.22002 * c^2 - 0.0001765 * c^2 * temperature
    pore_conductivity = 0.1 * c * polynomial^2 * porosity^1.5
    solid_conductivity = 1e5 * porosity^1.5
    dr = radius / shells
    capacitance_density = (49182 * 0.55) * (1 - porosity) * faraday^2 / (gas * temperature)
    kinetic_rc = gas * temperature * capacitance_density / (faraday * 3e7 * sqrt(c))
    area = [4pi * (dr * (k - 0.5))^2 for k in 1:shells]
    volume = [(4pi / 3) * dr^3 * (3k^2 - 3k + 1) for k in 1:shells]
    series = dr * (1 / pore_conductivity + 1 / solid_conductivity) ./ area
    capacitance = capacitance_density .* volume
    double_layer = 1e-30 .* area
    area_scale = 4pi * radius^2 * 1e4 * 5

    result = Vector{ComplexF64}(undef, length(omega))
    @inbounds for (j, w) in enumerate(omega)
        s = ComplexF64(0, w)
        kinetic = s / (1 + s * kinetic_rc)
        real_admittance, imag_admittance = 0.0, 0.0
        real_kinetic, imag_kinetic = real(kinetic), imag(kinetic)
        for k in eachindex(series)
            a = real_admittance + real_kinetic * capacitance[k]
            b = imag_admittance + imag_kinetic * capacitance[k] + w * double_layer[k]
            # Add the shell's shunt admittance, then apply its series resistance.
            real_denominator = 1 + series[k] * a
            imag_denominator = series[k] * b
            square = real_denominator^2 + imag_denominator^2
            real_admittance = (a * real_denominator + b * imag_denominator) / square
            imag_admittance = b / square
        end
        admittance = ComplexF64(real_admittance, imag_admittance)
        result[j] = area_scale * inv(admittance + s * 5e-6)
    end
    return result
end

end
