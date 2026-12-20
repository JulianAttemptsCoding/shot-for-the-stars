Question | Must an isolated cell survive to obtain the J from three cells? Check the fastest route backwards and try to refute necessity for slower routes.

Evidence | The [counterexample](../knight_three/no-survival.rle) begins at (0,0), (0,2), (1,3). It leaves S0 off and activates neighborhood classes 41, 97, 99, 108, 115, 119, 123, 124, 171 and 187. The full pattern joins the orbit at tick 16, shows a J orientation at tick 20, and repeats up to translation at ticks 24 and 32.

Check | Run `python discovery/knight_three/backward.py`. It checks the decoded MAP, all eight original J transitions, first entry and the translated repeats. The separate search with S0 held off, at most ten changes and 24 ticks found five hits for that seed. The fastest known six-tick path still needs S0. Working backwards along its specified history fixes exactly the same 68 classes and leaves 34 free. All 21 project tests pass.

Decision | S0 is essential for six-tick entry but unnecessary for three-cell entry in general. No minimum under the extra S0 restriction is asserted. Unresolved branches remain.

Next | An independent check can search the S0-off subset for paths shorter than 16. The archived six-tick proof and original five-cell result are unchanged.
