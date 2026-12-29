# Sources for the comparison

The earlier public claim is by Jaideep Sai Padhi. The [Zenodo deposit](https://doi.org/10.5281/zenodo.24146364) dated 11 November 2026 has one [PDF](https://zenodo.org/records/24146364/files/kerr_de_sitter_stability.pdf) of 511062 bytes. Its SHA-256 digest is `995d3ed9ef0fad4b7bc62a8383007e75e4c3f217f07f0f69eb181878fcc7a8dc`.

The [18 November repository](https://github.com/jaideepsaipadhi/kerr-de-sitter-stability-conjecture/tree/d1871df7b02f1e994b67d5764010d9cdc6b00313) supplies the paper source and scripts for Appendix A. To reconstruct the comparison snapshot inside a clone, run

```sh
git archive --prefix=padhi-code/ --format=zip -o padhi-code.zip d1871df7b02f1e994b67d5764010d9cdc6b00313 README.md certificates paper
```

The version distinction matters for the calculation of the accelerating Killing field. The article cites numbered lemmas and pages from the deposit, and identifies subsequent changes separately. The independent proof does not run or import these scripts.
