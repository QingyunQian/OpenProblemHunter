# Reproduction record for PC-4002

Use Python 3 with NumPy 2.4.3 and single-threaded BLAS. Compare the refinements and flux checks as documented in the proof.

Program [verify.py](verify.py), single process, exit status 0. This is an expert-reviewed problem with no official checking program.

```text
2 300 1.0 1.0 1 [-7.60737504 -7.54800697] [-7.54618273] 3.206519114829363e-09 2.6386049236700266e-09 centroid gap 1.6403075445790365 MFS 0.04964000417671478
3 600 1.0 1.0 1 [-7.60442237 -7.54513051] [-7.54330464] 3.658737195796092e-08 2.041863242442638e-08 centroid gap 1.6382558028879854 MFS 0.04968450260841481
3 1200 1.0 1.0 1 [-7.60368408 -7.54441196] [-7.54258579] 3.852850220140628e-07 1.7111809929920274e-07 centroid gap 1.6377226468569588 MFS 0.049692484344077234
2 600 0.0 1.0 1 [-7.59179152 -7.53161712] [-7.53161712] 4.5098819905645674e-09 4.917274691318569e-09 centroid gap 1.6374287266692176 MFS 2.0470775245584605e-11
2 600 1.0 1.0 0 [-7.52883394 -7.52604557] [-7.52604557] 2.52665706003012e-08 2.3933348732539026e-08 centroid gap 0.07587542650689313 MFS 3.4802734774075363e-12
CN inner probabilities 0.6690425040354482 0.24725776510383715 norm 1.0
response 3 1200 80.0 0.5 strength [0.00626271 0.00699567] gap tests [-7.60453174 -7.54523699]
response 3 2400 80.0 0.5 strength [0.00626416 0.00699702] gap tests [-7.60371142 -7.54443857]
response 4 2700 100.0 0.5 strength [0.00625684 0.00698455] gap tests [-7.60370815 -7.54443544]
response 3 1200 80.0 1.5 strength [0.00556344] gap tests [-7.54341117]
response 3 2400 80.0 1.5 strength [0.00556488] gap tests [-7.54261241]
response 4 2700 100.0 1.5 strength [0.00556354] gap tests [-7.54260917]
screening multiplier 0.95 centroid gap 1.5325407223220144
screening multiplier 1.05 centroid gap 1.7365136165044883
```

This is a frozen-spectator active-electron benchmark. The smaller molecular-field splitting is underestimated at 49.7 versus 80–85 meV. The centroid agreement is sensitive to screening.
