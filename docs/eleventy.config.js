// Eleventy v3 (ESM) config for the catsHTM-py docs site.
// Liquid templates, CUBE CSS assets, output to _site/. For a GitHub Pages project
// site the URLs need the repo name as a prefix — set PATH_PREFIX (the CI does
// this) and reference URLs through the `url` filter so links/assets stay correct.
import { EleventyHtmlBasePlugin } from "@11ty/eleventy";
import * as pagefind from "pagefind";

export default function (eleventyConfig) {
  eleventyConfig.addPassthroughCopy({ "src/assets": "assets" });
  eleventyConfig.setLiquidOptions({ jsTruthy: true });
  // Rewrite absolute-path URLs in output HTML to respect pathPrefix, so plain
  // markdown links like [Install](/install/) work on a Pages project site.
  eleventyConfig.addPlugin(EleventyHtmlBasePlugin);

  // Index the built site with Pagefind after each build, writing the search
  // bundle to <output>/pagefind/. Running it here (not just in the npm script)
  // means search is available under `eleventy --serve` too.
  eleventyConfig.on("eleventy.after", async ({ dir } = {}) => {
    const output = dir?.output || "_site";
    const { index } = await pagefind.createIndex();
    await index.addDirectory({ path: output });
    await index.writeFiles({ outputPath: `${output}/pagefind` });
    await pagefind.close();
  });

  return {
    dir: {
      input: "src",
      includes: "_includes",
      data: "_data",
      output: "_site",
    },
    pathPrefix: process.env.PATH_PREFIX || "/",
    templateFormats: ["md", "liquid"],
    markdownTemplateEngine: "liquid",
    htmlTemplateEngine: "liquid",
  };
}
