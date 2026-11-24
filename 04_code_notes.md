\# 01\_sweep\_fine.py: code notes

\## Imports



Imports cobra, numpy, json, and warnings. numpy is saved as np so it's easier to call. The model isn't imported here. It's loaded in its own block below.



\## Warning filter



Tells Python to ignore all warnings.



\## Constants (BD, AC)



BD and AC are strings holding the exchange reaction IDs EX\_btd\_RR\_e (butanediol) and EX\_actn\_\_R\_e (acetoin). They aren't loaded from the model and they aren't paths. Cobra uses these IDs to look up the reactions.



\## Load model



Loads the BiGG copy of the B. subtilis model, iYO844, from models2/, a folder with relevant bacterial models. The BioModels copy is wrong for this project because its exchange bounds are left open.



\## Biomass reaction (bio)



Finds every reaction with a nonzero objective coefficient and takes the first one. The model should have exactly one such reaction, the biomass reaction, so \[0] is safe only because the list has one item. If the list ever held more than one, \[0] would silently pick one of them.



\## Starting medium (base)



Makes a copy of the model's medium so the original isn't changed. Every run starts from this copy.



\## Grids and results dict (glcs, o2s, res)



glcs and o2s are ranges used for iteration. res converts the ranges to lists, creates empty lists for butanediol and acetoin, and creates a list for mu, the maximum growth rate.



\## Outer loop (glucose)



Loops through every glucose value. Three arrays are created here. rb holds butanediol production at each oxygen level. ra holds acetoin production at each oxygen level. rm holds the growth rates, one per oxygen level, for the current glucose value.



\## Inner loop (oxygen): set medium and solve growth



Makes md, a copy of base, for use inside this loop. base stays unchanged for the outer loop. md is built by writing the current glucose and oxygen values into the copy, saved as floats. The medium is then set on m from md. That change only exists in memory while the script runs.



The lower bound of the biomass reaction is saved as lo. The objective is set to bio, so the solver maximizes growth and finds the highest growth rate the model allows under the current medium. The result is saved to s.



On every pass, mu is appended to rm and vals is reset to \[]. vals holds the two product results for the current oxygen level. The status only changes the value of mu: it's the solver's objective value if the status is optimal, and 0.0 otherwise.



\## Inner loop: solve products with growth floor



Another loop over the two targets, BD and AC. It sets the lower bound of the biomass reaction to half of the maximum growth found above. That floor keeps growth at 50% of its maximum, so the bacteria can't optimize solely for product. The 50% level is an assumption the project made, not a measured value. t is then saved from solving for each target with that growth floor.



\## Store results and reset objective



Inside the product loop, vals.append adds each product value if the solver found an optimal answer. If not, it adds np.nan. After the product loop, the lower bound is set back to lo, its original value.



After the oxygen loop finishes for a glucose level, rb and ra are added to res. This happens once per glucose level, not once per oxygen level. mu is already in rm from the inner loop.



\## Save to JSON



Saves the results as a JSON file. JSON can't read numpy arrays natively, so they are converted first.



\## Edge rule



Any optimal peak at or above 15 mmol/gDW/h of O2 is dropped. This rule is about the oxygen grid's ceiling, not the range of the source data. The data only goes up to about 10 mmol/gDW/h, which is a separate issue.



\## Ratios and printed output



An edge filter decides which glucose levels count toward the results.



For each glucose level, the script takes the butanediol and acetoin lists and finds the oxygen level where each one is highest. np.nanargmax returns the position of the largest value and skips nan entries. rb and ra are converted to numpy arrays, so .mean() and .std() work properly. The ratios come from dividing g by ob and g by oa.



The script prints three lines at the end. The first is the butanediol mean, with its standard deviation and count. The second is the acetoin mean, with its standard deviation and count. The third is the separation, which is a ratio rather than a mean, standard deviation, or count. They are printed, not saved.

