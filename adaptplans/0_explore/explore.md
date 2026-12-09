Trace the workflow of this method, map the dependencies and codebase, and evaluate if you could rewrite everything in this workflow pure pythoni, and adapt in in custom simulation that share some similarity as cosolvent MD but use different molecules and with a different sampling stregegy. 
Inspect also the license of affected libraries.
Write report and/or research files of this exploration and evaluation session under the same directory as this file.

Do not install anything yet.
If you need to do some prelim test you may add to python path.
Ideally make it possible to run using only libs in current environment, if not possible to keep function or efficiency list the addition lib required.

Additional files provided for you:
I provide DAIS cloned to under this repo, its in gitignore for now. That one seems to be in R, if possible explore if its ok
I skip exprorer_msmd as I assume its for colsolvent sampling, while we already have our trajectory sample from a different method. correct me if its required. I also noticed this exproer_msmd need ambertools for tleap and cpptraj, while I assume tleap is for ff preparation so as we already have a set of trajectories with our selected FF topology,  we can ignore, suggest if we really need cpptraj in this method for grid calculation. before that we do have another grid-based method implemented in our another tool that allow us to consider weights in the grid calculation (since we use an enhanced sampling method that give weights for reweighting), I provided a prelim implementation of our tool in @adaptplans/0_explore/sdf_receptors.py
I attached the original paper of this repo in @adaptplans/0_explore/ci4c02111.pdf
