# Transient example netlists

- `ring_oscillator_3stage.sp`: three-stage CMOS ring with explicit initial state.
- `ring_oscillator_3stage_pulse_start.sp`: three-stage CMOS ring started by one PULSE edge.
- `rlc_pulse_response.sp`: driven RLC response with resistor loss, a load, and voltage/current probes.
- `cmos_sr_latch_timing.sp`: asynchronous SET/RESET latch timing and propagation example.
- `sram_6t_write.sp`: 6T SRAM write timing example.

Run any example with either integration method, for example:

```bash
./build/lspice_transient component/trans/test/netlists/rlc_pulse_response.sp --method tr
```
