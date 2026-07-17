import { execFileSync } from "node:child_process";
import { existsSync, writeFileSync } from "node:fs";
import { dirname, resolve } from "node:path";
import { fileURLToPath } from "node:url";

const root = resolve(dirname(fileURLToPath(import.meta.url)), "..");
const reports = resolve(root, "reports/hx308-ecgsmm");
const args = process.argv.slice(2);
const flagIndex = args.indexOf("--deliver-script");
const deliverScript = flagIndex >= 0 ? args[flagIndex + 1] : process.env.HX308_REPORT_DELIVER;

execFileSync(process.execPath, [resolve(reports, "build-artifact.mjs")], { cwd: reports, stdio: "inherit" });
if (!deliverScript) {
  console.log("artifact.json rebuilt; pass --deliver-script PATH or HX308_REPORT_DELIVER to rebuild portable HTML.");
  process.exit(0);
}
if (!existsSync(deliverScript)) throw new Error("Portable delivery script not found: " + deliverScript);
const receiptText = execFileSync(process.execPath, [deliverScript, "--input", resolve(reports, "artifact.json"), "--output", resolve(reports, "hx308-ecgsmm-report.html"), "--timeout-ms", "20000", "--screenshot", resolve(reports, "verification-failure.png")], { cwd: root, encoding: "utf8" });
const receipt = JSON.parse(receiptText);
if (!receipt.ok) throw new Error(receipt.error ?? "Portable report delivery failed");
writeFileSync(resolve(reports, "delivery-receipt.json"), JSON.stringify(receipt, null, 2) + "\n", "utf8");
console.log(receiptText.trim());
