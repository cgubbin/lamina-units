# lamina-units

Typed physical quantities and spectral coordinates for computational photonics.

[User guide](https://cgubbin.github.io/lamina-mode/packages/units/) · [Examples](https://cgubbin.github.io/lamina-mode/showcase/) · [Rust API](https://docs.rs/lamina-units/0.1.1/lamina_units/)

Use typed lengths, wavelengths, frequencies, angular frequencies, vacuum wavenumbers and angles. Spectral transforms map caller coordinates to the canonical vacuum angular wavenumber, including transformation derivatives.

```rust
use lamina_units::Wavelength;
let wavelength = Wavelength::nanometres(1550.0_f64);
let k0 = wavelength.vacuum_wavenumber().vacuum_angular_wavenumber();
let expected = 2.0 * std::f64::consts::PI / 1.55e-4;
assert!((k0.as_inverse_centimetres() - expected).abs() < 1e-6);
```

This angular wavenumber is in rad/cm. A wavelength in metres must first be converted to centimetres in the explicit formula. Do not confuse cyclic wavenumber `1/lambda` with angular wavenumber `2*pi/lambda`. See [conventions](https://cgubbin.github.io/lamina-mode/conventions/) for Python SI inputs.

```toml
[dependencies]
lamina-units = "=0.1.1"
```

## License

MIT OR Apache-2.0; see the repository license files.
