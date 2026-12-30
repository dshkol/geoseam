# Results of version 0.5.0

The main test of `v0.1.0`, run again with the solver that is released. Written before the run, 30 December 2026.

- **The maps are not new.** They are the same 18, and the solver was developed further after they had been looked at. This run can show that the released version has not slipped, not that it would do as well on maps nobody has seen. That evidence remains the first run of `v0.1.0`.
- **Conditions** as before: 8 regions, 20 regions and one region per 50 places, made from one measurement and scored on the other, both ways round, 5 seconds plus 5 per 1,000 places, one core for every method, no price on borders. The rivals run again beside it: AZP annealing from REDCAP, Ward and SKATER.
- **The mark** is the one of the first test, on the second measurement: a lead over AZP annealing from REDCAP with a 95% interval clear of zero, and ahead on at least 12 of 18 maps.
- **Against `v0.1.0`,** run for run: it has slipped if the 95% interval of the difference lies wholly on the worse side of zero.
- **With default options,** `compactness = 0.4` and `effort = 1`, is reported beside it and has no mark: it pays for simpler shapes, and stops by effort.
