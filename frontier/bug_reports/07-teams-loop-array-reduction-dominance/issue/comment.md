Not confirmed in the source: the array reduction seems to be lost or misplaced in the teams-loop lowering, since `target parallel loop` and `target teams distribute parallel do` with the same clause compile.

Workaround: use `target teams distribute parallel do`. This is the obvious alternative for the do concurrent array reduction bug (<06>), which is how this one was found.
