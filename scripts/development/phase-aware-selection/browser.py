"""Check the saved phase replay with separate offline Chrome contexts."""
import json
from pathlib import Path
import sys

from playwright.sync_api import expect, sync_playwright

root, out, chrome = (Path(arg).resolve() for arg in sys.argv[1:])
out.mkdir(parents=True, exist_ok=False)
unknown = root / "CLOSURE-B-unknown"
changed = json.loads((unknown / "phase-evidence-change.json").read_text())["candidate_id"]
errors, requests, checks = [], [], []

with sync_playwright() as pw:
    browser = pw.chromium.launch(executable_path=str(chrome), headless=True)

    def session(path):
        context = browser.new_context(accept_downloads=True)
        page = context.new_page()
        page.on("pageerror", lambda error: errors.append(str(error)))
        page.on("request", lambda request: requests.append(request.url)
                if request.url.startswith(("http:", "https:")) else None)
        page.goto(path.as_uri())
        return context, page

    def download(page, selector, file):
        with page.expect_download() as result:
            page.locator(selector).click()
        dest = out / file
        result.value.save_as(dest)
        return dest

    context, page = session(unknown / "private.html")
    for sequence, condition in {"MKACDFGH": "trans", "MAACDFGH": "trans", "MTACDFGH": "cis"}.items():
        matches = page.locator("tbody#rows tr").filter(has_text=sequence)
        expect(matches).to_have_count(2)
        for row in matches.all():
            expect(row).to_contain_text("phase_dependent")
            expect(row).to_contain_text(condition + " (")
    checks.append("six predicted candidates with dedicated cis/trans condition column")
    page.get_by_role("button", name=changed, exact=True).click()
    expect(page.locator("#selected-origins")).to_contain_text("phase_causal_event_ids")
    expect(page.locator("#selected-predictions")).to_contain_text("0.6")
    checks.append("Origin details and external fixed score")
    page.locator("#review-state").select_option("accepted")
    page.locator("#review-record").click()
    saved = download(page, "#review-save", "review.json")
    context.close()

    context, page = session(unknown / "private.html")
    page.locator("#review-load").set_input_files(str(saved))
    expect(page.locator("#review-notice")).to_contain_text("レビューを再開しました")
    page.get_by_role("button", name=changed, exact=True).click()
    expect(page.locator("#review-state")).to_have_value("accepted")
    checks.append("private review resumes in another context")
    context.close()

    context, page = session(unknown / "phase-evidence-change.html")
    page.locator("#review-load").set_input_files(str(saved))
    page.get_by_role("button", name=changed, exact=True).click()
    expect(page.locator("#candidate-review")).to_contain_text("根拠更新・再確認が必要")
    rejected = download(page, "#review-export", "stale-accepted.tsv")
    assert len(rejected.read_text().splitlines()) == 1
    checks.append("phase evidence update requires reconfirmation")
    context.close()

    context, page = session(unknown / "share.html")
    expect(page.locator("#review-controls")).to_be_hidden()
    data = page.locator("#report-data").text_content()
    assert changed not in data and "review" not in json.loads(data)
    assert "event_id:" not in data and "Event-" in data
    expect(page.locator("tbody#rows")).to_contain_text("phase_dependent")
    checks.append("shared view pseudonymizes condition IDs")
    context.close()

    context, page = session(root / "CLOSURE-A-conditional-only" / "private.html")
    page.locator("tbody#rows button").first.click()
    expect(page.locator("#selected-origins")).to_contain_text("phase_invariant")
    expect(page.locator("#selected-origins")).to_contain_text("unresolved_phase_context")
    checks.append("invariant Origin and noncausal phase peer visible")
    context.close()
    assert not errors and not requests, (errors, requests)
    result = {"status": "PASS", "browser": browser.version, "checks": checks,
              "isolated_contexts": 5, "errors": errors, "network_requests": requests}
    (out / "receipt.json").write_text(json.dumps(result, indent=2) + "\n")
    browser.close()
print(json.dumps(result))
