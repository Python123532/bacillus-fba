AI USAGE DISCLOSURE: SUMMARY (verbatim prompt log not available)

Tool: Claude (Anthropic), models Opus 5 and Opus 5.5. No other generative AI was used. Ome chat conversation. The first (project work, October 20, 2026 to December 2, 2026) is not available; I have screenshots of the code and results from it, attached as supporting evidence.

## a. Where AI was used, and where it was not

Used for: (1) comparing candidate chemical pairs, (2) wording the claim, (3) finding papers for validation, (4) debugging my code, (5) learning the reservoir model, (6) generating two sections of reservoir code (05 Steps 2 and 3), (7) suggesting statistical methods and alternatives, (8) advising what to include in the methodology and checking its accuracy, (9) Git/GitHub workflow.

Not used for: choosing the organism, the stoichiometry and NADH balance, writing the text of my paper, poster or methodology, or choosing the final statistical methods. I wrote that text myself.

## b. Summary of prompts and responses

1. Choosing chemicals. I asked which chemical pairs would be best to compare and asked for three pairs. I had Claude present them as bullet points so I would not be biased. I rejected two of the three pairs and chose butanediol and acetoin myself because I judged them the best fit.

2. Wording the claim. I gave Claude my claim from my own stoichiometry. Over about five rounds, Claude pushed back on specificity (my first three versions were too broad). The last two rounds were grammar and accurate wording. I edited every version.

3. Literature. Claude proposed the papers used for validation (Rebecchi, Heyman, Sauer, Tannler, Chan, Blazquez, Renna, Nicholson and others). I did not reject any. I checked each paper myself by reading the abstract, then going section by section to where the relevant content would be, including tables and figures (for example, the data table rather than the hypothesis for the Rebecchi fits). I checked the numbers Claude described against the values reported in the papers.

4. Debugging, by script. In each case I wrote the code, got stuck, and Claude pointed to where the problem was. I isolated and fixed it.
- 01: bounds and JSON creation, for-loop edge cases, and a logic error in how I formatted the biomass definition.
- 02: defining the graphs, setting up the numerical equation, overflow errors in np.exp, and non-convergence of the fit.
- 02b: numpy and np.argmax issues, JSON loading, and making the "what this check cannot do" section accurate.
- 03 and 06: Claude flagged fragility, such as solver tolerance differences (GLPK vs other solvers), dependence on the exact model file version, suppressed warnings, the medium being replaced wholesale, 1e-9 bounds below solver tolerance, and a sentinel value (c_min = 0.0) that could hide a failed search. These sections also contained errors from Claude in parameters and code ordering, which I found and reported back to it (see item 5).
- 07: bounds and graph axis errors that Claude helped me identify.

5. Errors Claude made, which I caught. I did not accept Claude's code without checking it.
- 07: the Rebecchi fit used the wrong y-axis step scaling.
- 05: Claude initially used the wrong root oxygen values and parameters. I found this while reviewing the code to understand it.
- 06: Claude got the biomass lower and upper bounds wrong. My original lower bound was also wrong. I worked out the correct one and Claude validated it.
- 03 and 06: errors in parameters and code ordering. I found them and told Claude.
- GitHub: Claude's instructions skipped running git status before moving on. I caught that, and the order of the push and the fresh clone.

6. Reservoir model (05). I understood the ODE reasonably well, kLa somewhat, and Michaelis-Menten kinetics and bisection almost not at all. I asked Claude to explain them and to list alternatives. I chose the original methods because the alternatives were worse for my purposes. Michaelis-Menten uptake: a straight line never levels off (unrealistic), a Hill equation needs an extra parameter I have no data for, and dual Monod needs a glucose constant I cannot justify. Bisection: Newton's method can jump or miss because the slope can jump, and a grid scan is limited in accuracy by grid fineness. Claude generated the code for Steps 2 and 3 after my attempts failed. I changed little of it, but I can now explain it line by line.

7. Statistics. Claude suggested statistical methods and alternatives. I chose the ones used (logistic fit, bootstrap, AIC) myself and can justify them.

8. Methodology. I wrote all the text. Claude advised me on what to include and what to leave out, then checked that what I wrote was accurate for the methodology. I made the final decisions and wrote everything in my own words.

9. Writing elsewhere. All other text in my paper and poster is my own. Where Claude gave outlines or example wording, I rewrote everything.

11. Mentor. My mentor validated my initial research idea. I am informing them of the extent of my AI use.
