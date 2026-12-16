# Independent schedule audit for PC-90072

This optional Python 3.10+ check uses the original [H33 file](https://github.com/yeon-lee/QEDist/blob/dd6a78c85ea3f3bf9f79601f990e2f3371fbbdc0/examples/catalogue/paper/LS-H33-3X9.json), obtained separately, and the solver's generated files. Its only Python dependencies are in the standard library. Generate `columns.txt`, `heavy.txt` and `plan.txt` using the main verifier before running this check if those files are absent.

Run the following in the directory containing `independent.py`, supplying the original JSON path and the directory with those three generated files.

```sh
python3 -IS independent.py /path/to/LS-H33-3X9.json /path/to/materials > observed.txt
diff -u independent.txt observed.txt
```

The reference input was verified against the GitHub blob `1d81a9a4118c57200c2417bcbb7cc7e9b9c2c350` at commit `dd6a78c85ea3f3bf9f79601f990e2f3371fbbdc0`. Its full-file SHA-256 digest is `34d97bb03d88bbe3f00045d0a19e4f3d60cb2929c62663fe2a44ff16bd66c7ae`. The script checks canonical array hashes to permit whitespace differences.

The audit checks the column orientation, low-pivot binary ranks, witnesses, sector exchange, every exterior-weight schedule through weight 17, the count of representatives via Burnside's lemma, and every possible pattern of nine light block weights with total at most 14 in the mixed case. It checks all three copies of the heavy restriction in each triple. To verify the lower bound one must also run the solver's exhaustive classical and mixed searches.

This check was developed separately from the solver and run on 16 December 2026 with assistance from OpenAI Codex.
