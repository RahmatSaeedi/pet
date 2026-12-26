-- theme/volume-cover.lua -- a volume's PDF carries its own number.
--
-- For a volume edition (metadata `bookvolume`, written by tools/build_volume.py)
-- the PDF gets the cover made for that volume (cover/volumes/volN.pdf, see
-- tools/build_cover.py --volume N) and «… — جلد هشتم» in the title that viewers
-- show. The title page prints the volume through `subtitle`. For the EPUB the
-- profile names the cover and tools/fix_epub.py completes the title.
-- Does nothing in the whole-book editions.
if not quarto.doc.is_format("latex") then return {} end

return {
  Pandoc = function(doc)
    local v = doc.meta.bookvolume
    if not v or not v.title then return nil end
    local cover = "cover/volumes/vol" .. pandoc.utils.stringify(v.n) .. ".pdf"
    quarto.doc.include_text("in-header", string.format(
      "\\def\\BookCover{%s}\n\\AddToHook{begindocument/before}{\\hypersetup{pdftitle={%s}}}",
      cover, pandoc.utils.stringify(v.title)))
  end
}
