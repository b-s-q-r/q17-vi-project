# Q17: full group research-blog draft

Prepared 5 December 2026 for David Wang, Bryan, Ananya, and Samarth.

## Put the blog online with GitHub Pages

1. Extract `q17_full_group_blog_reviewed_upload.zip` on your computer.
2. Open your GitHub repository, choose **Add file → Upload files**, and upload the extracted contents. `index.html` must be at the repository's top level, alongside `assets`, `figures`, `data`, and the other folders. Upload the contents, not the ZIP and not an extra enclosing folder. Include the `.nojekyll` file.
3. Commit the upload to `main`. Replace the repository's starter README with this README if needed.
4. Open **Settings → Pages**. Under **Build and deployment**, choose **Deploy from a branch**, then **main** and **/(root)**, and save.
5. Wait for deployment. Pages will show the public address, usually `https://USERNAME.github.io/REPOSITORY/`. Open that address to check the article and appendix.
6. Share the website address with teammates. The assignment submission is the public website link, not this ZIP. The latest supplied announcement places the blog deadline on December 11; it does not specify a time.

Teammates can read the public page without becoming collaborators. To let them edit directly, add their GitHub usernames through **Settings → Collaborators → Add people**; each person must accept the invitation. You can do this before or after the first deployment. Agree on changes before editing the same file.

This package contains the audited full group draft, incorporating the December 5 review against Q17, the teammates' sources, and the latest supplied course announcements. It adds the existing restricted-results context, qualifies the finite-objective comparison, and separates target and fitted-covariance notation. Review names, contribution wording, and any additional teammate research history together before the final submission. No repository was changed or site published by creating this package.

## Files and editing

- `index.html`: complete research article, with embedded prose and TeX equations.
- `appendix.html`: seventh-order derivation and scope.
- `assets/style.css` and `assets/site.js`: responsive layout and contents navigation.
- `figures/`: seven figures in SVG and PNG formats.
- `data/`: the six derived comparison/data files used in the article.
- `sources/`: the supplied theory and Samarth computational snapshot.
- `code/`, `validation/`, and `requirements.txt`: Bryan's analysis and retained verification record.
- `analysis_methods.md`, `results_discussion.md`, `appendix_seventh_order.md`: retained detailed Bryan materials. The full group article is `index.html`.
- `downloads/q17_reproducibility.zip`: complete original analysis bundle for reproducing the science. Its README describes the Python workflows and distinguishes analysis from a full source rerun.
- `.nojekyll`: tells GitHub Pages to serve the static files directly.

Edit article text in `index.html`, keeping HTML tags and TeX delimiters intact. Edit the proof in `appendix.html`. Commit changes to `main` to trigger a fresh Pages deployment. No build tools or Python server are needed on GitHub Pages.

All article text, data, and figures are included. MathJax 3.2.2 is loaded from jsDelivr to render equations, so equation rendering requires internet access. Without it, equations remain readable as TeX. A local preview can be opened by double-clicking `index.html`; a local static web server also works. Python code is downloadable research material and does not execute in the browser.

## Provenance and limits

The numerical data and scientific source files are retained from the verified analysis bundle. The public reproduction copy omits the course-only slide-submission Google Drive folder link from its README; the original local archive is unchanged. The blog-building stage does not claim a new complete experiment run. Historical validation records are evidence of their recorded runs, not newly performed tests. Historical packaging hashes describe that earlier bundle; `PUBLIC_EXPORT_MANIFEST.json` records this separate website export.

The original mean source retains its earlier sixth-order interpretation. The article and appendix explain the corrected seventh-order leading term for the standard skew-normal with both Gaussian mean and variance optimized. This local result does not solve Q17's general mean-bound problem. The correlation result remains a proposed theorem; diagnostics remain empirical rather than global certificates.

No new open-source license is assigned by this package. Original sources, figures, and cited research remain attributed to their authors.
