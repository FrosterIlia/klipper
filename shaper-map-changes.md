# position-shaper (Klipper fork)

Gives each spot on the bed its own input shaper, set from a measured resonance map. Stock Klipper uses one shaper per axis for the whole bed. On this printer, Y resonance ranges from 52 to 66 Hz across the bed.

## Changes (2 commits on master, ~535 lines)
- `klippy/extras/position_shaper.py` (new): loads the map JSON, checks that it is an evenly spaced grid, builds each node's shaper and sends it to C.
- `klippy/chelper/kin_shaper.c`: stores the map. For every step, it blends the shapers of the 4 nodes around the head (bilinear, or `zones` mode).
- `klippy/chelper/__init__.py`: one declaration so Python can call the new C function.

## Config
```ini
[input_shaper]      # required; still the on/off switch
[position_shaper]
map_file: ~/resonance_data/resonance_map_latest.json
mode: continuous    # or zones
zone_band: 40       # mm, zones only
autoload: True
```

## Commands
`POSITION_SHAPER_LOAD [FILE=] [MODE=] [ZONE_BAND=]`, `POSITION_SHAPER_CLEAR`, `POSITION_SHAPER_STATUS`

## Notes
- The map is loaded with one flush, so the toolhead never stops mid-print. Straight moves at constant speed are not changed.
- The grid must be a full rectangle with even spacing.
- The map gains little with `3hump_ei`. It is meant for short shapers like `mzv`.
