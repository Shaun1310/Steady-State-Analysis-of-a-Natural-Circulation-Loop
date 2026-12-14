# Steady-State Analysis of a Natural Circulation Loop

**Author:** Shaun Shoby

A natural circulation loop moves water without a pump: water heated at the bottom
rises, water cooled at the top sinks. This project calculates the steady flow rate
in a rectangular loop with a horizontal heater and a horizontal cooler (HHHC), and
shows how it changes with the loop height H.

<img src="docs/images/loop_schematic.png" alt="Loop layout" width="450">

## Given data

| Quantity | Value |
|---|---|
| Loop inside diameter, D | 10 mm |
| Heater power, Q | 1 kW |
| Heater and cooler length | 0.8 m each |
| Horizontal leg length | 1.6 m each |
| Loop height, H | 2 m to 97 m, in steps of 5 m |
| Cooler | tube-in-tube; inner tube OD 12 mm, outer tube ID 20 mm |
| Cooling water | 10 °C inlet, 40 L/min |
| Loop material | stainless steel |

## Method

The buoyancy head is set equal to the pipe friction loss, together with the heat
balance Q = m cp ΔT:

    Grm = D³ ρ² β g Q H / (A μ³ cp)
    Re  = [ 2 Grm / (p Lt/D) ] ^ (1 / (3 - b))

where the friction factor is f = p / Re^b and Lt = 2H + 3.2 m is the loop length.

| Flow | p | b |
|---|---|---|
| Laminar (Re ≤ 2000) | 64 | 1 |
| Turbulent (Re > 2000) | 0.316 | 0.25 |

- **Part A** uses water properties fixed at 30 °C.
- **Part B** finds the water temperature from the cooler: guess the average loop
  temperature, calculate the flow, work out the temperatures needed to remove 1 kW,
  and repeat until the value stops changing.

## Results

| | H = 2 m | H = 97 m |
|---|---|---|
| Part A: flow rate (L/min) | 0.468 | 0.622 |
| Part A: Reynolds number | 1239 | 1648 |
| Part A: temperature rise (°C) | 30.8 | 23.2 |
| Part B: flow rate (L/min) | 0.592 | 0.704 |
| Part B: hot leg temperature (°C) | 71.7 | 64.0 |
| Part B: cold leg temperature (°C) | 47.1 | 43.4 |

The flow rate rises quickly at small heights and then levels off, because a taller
loop gains buoyancy but also gains pipe length and friction.

![Flow rate against height](figures/graph1_flow.png)
![Reynolds number against height](figures/graph2_reynolds.png)
![Temperature rise against height](figures/graph3_temperature_rise.png)
![Flow rate with the cooler](figures/graph4_flow_with_cooler.png)
![Loop temperatures with the cooler](figures/graph5_loop_temperatures.png)

## Assumptions and limitations

- Bend losses are neglected.
- The cooler is taken as counter-flow, with a steel conductivity of 15 W/m·K.
- Part B is an estimate. The Gnielinski heat transfer correlation is meant for
  Re above 3000, and the loop here is at about 2600 to 2900.
- Buoyancy effects on heat transfer inside the cooler are ignored.

## How to run

    pip install -r requirements.txt
    cd figures
    python ../src/ncl_simple.py

The script prints both result tables and saves the graphs in the current folder.

## Folder layout

    src/           Python script
    figures/       graphs produced by the script
    docs/images/   loop diagram

## License

MIT. See [LICENSE](LICENSE).
