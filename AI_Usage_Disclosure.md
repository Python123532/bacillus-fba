AI USAGE DISCLOSURE: SUMMARY (verbatim prompt log not available)

Tool: Claude (Anthropic), models Opus 5 and Opus 5.5. No other generative AI was used. Two chat conversations. (1) An exploratory chat before the project officially began (November 16 to 18, 2026), attached as a partial prompt log of three entries(see science fair paperwork). (2) The project chat (November 20 to December 2, 2026), which is not available because I accidentally deleted it while cleaning up old chats, before I had exported it. I kept screenshots of my code and results from it, attached as supporting evidence.

## a. Where AI was used, and where it was not

Used for: (1) comparing candidate chemical pairs, (2) wording the claim, (3) finding papers for validation, (4) debugging my code, (5) learning the reservoir model, (6) generating two sections of reservoir code (05 Steps 2 and 3) and some parts of Step 4, (7) suggesting statistical methods and alternatives, (8) advising what to include in the methodology and checking its accuracy, (9) building the poster layout and design from a reference image, including writing three poster-making scripts, (10) generating images of the acetoin and 2,3-butanediol molecules, (11) formatting my results into tables and rendering equations as LaTeX images, (12) mock-judge feedback on the poster and verification of my materials and version list, (13) Git/GitHub and command-line (CLI) workflow.

Not used for: choosing the organism, the stoichiometry and NADH balance, or choosing the final statistical methods. I wrote all of the text of my paper, poster and methodology myself, including the figure captions and panel tags. Claude only formatted my data into tables and result tiles and made the graphics (see items 10 and 11).

## b. Summary of prompts and responses

1. Choosing chemicals. I asked which chemical pairs would be best to compare and asked for three pairs. I had Claude present them as bullet points so I would not be biased. I rejected two of the three pairs and chose butanediol and acetoin myself because I judged them the best fit.

2. Wording the claim. I gave Claude my claim from my own stoichiometry. Over about five rounds, Claude pushed back on specificity (my first three versions were too broad). The last two rounds were grammar and accurate wording. I edited every version.

3. Literature. Claude proposed the papers used for validation (Rebecchi, Heyman, Sauer, Tannler, Chan, Blazquez, Renna, Nicholson and others). I did not reject any. I checked each paper myself by reading the abstract, then going section by section to where the relevant content would be, including tables and figures (for example, the data table rather than the hypothesis for the Rebecchi fits). I checked the numbers Claude described against the values reported in the papers.

4. Debugging, by script. In each case I wrote the code, got stuck, and Claude pointed to where the problem was. I isolated and fixed it.
- 01: bounds and JSON creation, for-loop edge cases, and a logic error in how I formatted the biomass definition.
- 02: defining the graphs, setting up the numerical equation, overflow errors in np.exp, and non-convergence of the fit.
- 02b: numpy and np.argmax issues, JSON loading, and making the "what this check cannot do" section accurate.
- 03, 03b and 06: Claude flagged fragility, such as solver tolerance differences (GLPK vs other solvers), dependence on the exact model file version, suppressed warnings, the medium being replaced wholesale, 1e-9 bounds below solver tolerance, and a sentinel value (c_min = 0.0) that could hide a failed search. These sections also contained errors from Claude in parameters and code ordering, which I found and reported back to it (see item 5).
- 07: bounds and graph axis errors that Claude helped me identify.

5. Errors Claude made, which I caught. I did not accept Claude's code without checking it.
- 07: the Rebecchi fit used the wrong y-axis step scaling.
- 05: Claude initially used the wrong root oxygen values and parameters. I found this while reviewing the code to understand it.
- 06: Claude got the biomass lower and upper bounds wrong. My original lower bound was also wrong. I worked out the correct one and Claude validated it.
- 03 and 06: errors in parameters and code ordering. I found them and told Claude.
- Poster: the first 2,3-butanediol image was the wrong stereoisomer (meso). I questioned it because it looked odd compared with what I had seen online, and it was corrected.
- GitHub: Claude's instructions skipped running git status before moving on. I caught that, and the order of the push and the fresh clone.

6. Reservoir model (05). I understood the ODE reasonably well, kLa somewhat, and Michaelis-Menten kinetics and bisection almost not at all. I asked Claude to explain them and to list alternatives. I chose the original methods because the alternatives were worse for my purposes. Michaelis-Menten uptake: a straight line never levels off (unrealistic), a Hill equation needs an extra parameter I have no data for, and dual Monod needs a glucose constant I cannot justify. Bisection: Newton's method can jump or miss because the slope can jump, and a grid scan is limited in accuracy by grid fineness. Claude generated the code for Steps 2 and 3 after my attempts failed, and also generated some parts of Step 4 (I coded most of Step 4 myself). I changed little of the generated code, but I can now explain it line by line. I coded Step 1 and Steps 5 and 6 myself, and Claude validated them.

7. Statistics. Claude suggested statistical methods and alternatives. I chose the ones used (logistic fit, bootstrap, AIC) myself and can justify them.

8. Methodology. I wrote all the text. Claude advised me on what to include and what to leave out, then checked that what I wrote was accurate for the methodology. I made the final decisions and wrote everything in my own words.

9. Poster outline. I found a poster layout and screenshotted it from a YouTube video of Rishab Kumar Jain's ISEF board (https://www.youtube.com/watch?v=qWERHVs14uE). I used it only as a layout reference for section order and structure, not for any content. I gave the screenshot to Claude, which generated a section-by-section outline for my poster. I then iterated on it with Claude to add new sections. Claude built the poster on a design canvas. That covers the three-column structure and the section order (reordered after a mock-judge review), the fonts (changed to Arial after I asked), and the fitting and render checks. What Claude made was a pure layout: empty boxes with section headings and no images or content inserted. I did the rest myself. I moved every image into its box, entered all of the text, color-coded the text, and built the timeline box.

10. Molecule images. I asked Claude to create ball-and-stick models of acetoin and 2,3-butanediol (poster banner). Claude rendered them from each molecule's structure with RDKit (3D shape) and Matplotlib (drawing). The acetoin model was checked as C4H8O2 in the (R) form, matching the model's actn__R. Claude's first 2,3-butanediol image was the wrong stereoisomer (meso). I noticed it looked odd compared with what I had seen online and mentioned it. Claude caught the error on re-check and fixed it to (2R,3R), C4H10O2, the form my model uses. Both images are labeled AI-created on the poster.

11. Poster graphics, tables and equations. All of the content is mine. Claude did the presentation.
- Source scripts: Claude wrote 08_molecule_models.py, 09_equations.py and 10_poster_layout.py, and the SVG file for the reservoir diagram. These scripts are AI-written.
- Checking: I checked every equation and every figure that Claude made.
- Reservoir diagram (Introduction): Claude wrote it as SVG code (air pump, air stone, bubbles, lettuce raft, roots, Bacillus cells, and the kLa(C* - C) supply term), then rendered it and checked that no text overlapped and the labels match the model.
- Pathway diagram (Prediction box): Claude built it as HTML boxes (glucose to 2 pyruvate with 2 NADH, to acetolactate, to acetoin and 2,3-butanediol), matching my stoichiometry.
- Equation images: Claude created all of the equation images on the poster. They are written in LaTeX notation and rendered as images with Matplotlib mathtext. These are the FBA setup, the reservoir oxygen balance (matching line 18 of 05_reservoir_coupling.py), the uptake limits, the two balanced reactions (acetoin and butanediol), the prediction ratio, and the logistic fit (x0 = 7.76, k = 0.43 from 02). I checked each against my code and hand calculations.
- Tables and result tiles: Claude formatted my data into the Variables, GB03 gene, Robustness, Statistics and Pass/Fail Ledger tables and six result tiles, and re-checked the numbers against my script outputs and gene log. Each is captioned as formatted by Claude. I checked the values and then copied the tables into the poster myself.
- Figures 1 to 6: my 07_figures.py made them. Claude placed them on the poster. Its first version included template captions and panel tags that I did not ask for. I replaced them and wrote all of the captions and panel tags myself. The end of Fig 2's title is clipped in the image itself.

12. Poster review and verification. Claude acted as a mock judge and gave me feedback on the poster. We discussed it, and I decided what to change. Claude's layout used a blue color scheme throughout, and I accepted it and used blue as well. I wrote the Materials box and the requirements list from my own rough idea, then asked Claude to verify it. Claude told me parts of it were wrong, and that part was corrected. I built the timeline from my commits. I wrote all of the references myself.

13. Command line (CLI). I ran the simple commands myself (git status, git add, git push, git pull and similar), and Claude validated them. Claude wrote the xcopy command. I learned its syntax from Claude but did not write it myself.

14. Writing elsewhere. I wrote the main text of my poster and paper myself, including the title, introduction, question and hypothesis, methodology wording, conclusions, limitations, table labels, result-tile labels, figure captions, panel tags, timeline, Materials box and the full reference list. Where Claude gave outlines, template text or example wording, I rewrote everything.
