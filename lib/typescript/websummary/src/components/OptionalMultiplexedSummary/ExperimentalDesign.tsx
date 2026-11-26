import React from "react";

import type { ExperimentalDesign } from "./types";
import { getDataTest } from "./utils";

const CSV = ({ csv }: { csv: string }) => {
  return (
    <section className="csv summary_border">
      <h3>Input CSV</h3>
      <div className="code-wrapper">
        <code data-test={getDataTest("experimental-design-csv")}>{csv}</code>
      </div>
    </section>
  );
};

const CommandLine = ({ commandLine }: { commandLine: string }) => {
  return (
    <section className="csv command-line summary_border">
      <h3>Command line</h3>
      <div className="code-wrapper">
        <code data-test={getDataTest("experimental-design-command-line")}>
          {commandLine}
        </code>
      </div>
    </section>
  );
};

export default ({ command_line, csv }: ExperimentalDesign) => (
  <article
    className="experimental-design"
    data-test={getDataTest("experimental-design")}
    key="Experimental Design"
  >
    <CommandLine commandLine={command_line} />
    {csv && <CSV csv={csv} />}
  </article>
);
