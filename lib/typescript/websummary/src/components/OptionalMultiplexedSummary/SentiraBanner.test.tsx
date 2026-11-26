/** @jest-environment jsdom */

import { describe, expect, test } from "@jest/globals";
import { render, screen } from "@testing-library/react";
import React from "react";

import Page from "./Page";
import SentiraBanner, { SENTIRA_URL } from "./SentiraBanner";

describe("SentiraBanner", () => {
  test("links to Sentira in a new tab", () => {
    render(<SentiraBanner />);

    const link = screen.getByRole("link", { name: "Sentira Single Cell" });
    expect(link.getAttribute("href")).toBe(SENTIRA_URL);
    expect(link.getAttribute("target")).toBe("_blank");
    expect(link.getAttribute("rel")).toBe("noopener noreferrer");
  });

  test("renders above the page content", () => {
    const { container } = render(
      <Page>
        <article>summary content</article>
      </Page>,
    );

    const banner = container.querySelector('[data-test="sentira-banner"]');
    const content = container.querySelector("article");
    expect(banner).not.toBeNull();
    expect(content).not.toBeNull();
    expect(
      banner!.compareDocumentPosition(content!) &
        Node.DOCUMENT_POSITION_FOLLOWING,
    ).toBeTruthy();
  });
});
