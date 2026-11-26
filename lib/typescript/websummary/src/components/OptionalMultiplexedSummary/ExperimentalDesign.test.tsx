/** @jest-environment jsdom */

import { describe, expect, test } from "@jest/globals";
import { render, screen } from "@testing-library/react";
import React from "react";

import ExperimentalDesign from "./ExperimentalDesign";
import { makeExperimentalDesign } from "./test-utils";

describe("ExperimentalDesign", () => {
  test("renders the command line above the input CSV", () => {
    const { container } = render(
      <ExperimentalDesign
        {...makeExperimentalDesign({
          command_line: "cellranger count --id=test",
          csv: "[gene-expression]\nreference,/ref",
        })}
      />,
    );

    const commandLine = screen.getByText("cellranger count --id=test");
    expect(commandLine.tagName).toBe("CODE");
    const headings = Array.from(container.querySelectorAll("h3")).map(
      (h) => h.textContent,
    );
    expect(headings).toEqual(["Command line", "Input CSV"]);
  });

  test("renders an empty command line box when none was recorded", () => {
    const { container } = render(
      <ExperimentalDesign
        {...makeExperimentalDesign({ command_line: "", csv: "a,b" })}
      />,
    );

    const code = container.querySelector(
      '[data-test="experimental-design-command-line"]',
    );
    expect(code).not.toBeNull();
    expect(code?.textContent).toBe("");
  });
});
