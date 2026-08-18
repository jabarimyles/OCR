/* Adapted from FullModifiedLevenshtein.sas (jabarimyles/OCR).
   The original reads scanned-OCR .txt files from a hardcoded Windows
   folder via `filename ... pipe "dir /B ..."`. Here the same doc/font/dpi
   naming convention (doc_font_dpi.txt, doc_gt.txt) and the same
   scan_list / gt_list split logic is kept, but the file list and the
   scanned/ground-truth text bodies are supplied inline instead of read
   from disk, so the bundle is self-contained. */

data all_list;
  length file_name $256;
  input file_name $256.;
  datalines;
doc1_arial_300.txt
doc1_gt.txt
doc2_tnr_150.txt
doc2_gt.txt
;
run;

/* same split as upstream: files named *_gt.txt are ground truth,
   everything else is a scanned/OCR candidate */
data scan_list gt_list;
	set all_list;
	if scan(file_name,2,"_")="gt.txt" then output gt_list;
	else output scan_list;
run;

/* inline stand-ins for the scanned OCR text bodies upstream reads via
   INFILE FILEVAR from &dirname\<file_name> */
data ocr_text;
  length file_name $256 text $32767;
  infile datalines dsd dlm='|' truncover;
  input file_name $ text $;
  datalines;
doc1_arial_300.txt|Hello World this is a scan
doc2_tnr_150.txt|Hcllo VVorld tlus is a scan
;
run;

data temp_scan(keep=file_name text);
	length text $32767;
	merge scan_list(in=inlist) ocr_text;
	by file_name;
	if inlist;
run;

/*remove unprintables -- same NOTPRINT sweep as upstream*/
data temp_scan(drop=test);
  length quality $50;
  set temp_scan;

  do until(test=0);
    test=notprint(text);
    if test>0 then do;
      substr(text,test,1)=' ';
      end;
    end;

	short_file_name=scan(file_name,1,'.');
	doc=scan(short_file_name,1,'_');
	font=scan(short_file_name,2,'_');
	dpi=scan(short_file_name,3,'_');
	if dpi="300" then quality="high";
	else if dpi="150" then quality="low";
run;

/* inline stand-ins for the ground-truth text bodies */
data gt_text;
  length file_name $256 text $32767;
  infile datalines dsd dlm='|' truncover;
  input file_name $ text $;
  datalines;
doc1_gt.txt|Hello World this is a scan
doc2_gt.txt|Hello World this is a scan
;
run;

data temp_gt;
	length text $32767;
	merge gt_list(in=inlist) gt_text;
	by file_name;
	if inlist;

	short_file_name=scan(file_name,1,'.');
	doc=scan(short_file_name,1,'_');
run;

/*combine gt & scanned -- same as upstream*/
data temp_all;
	length category $50.;
	set temp_scan temp_gt;
	length=length(text);
	if missing(font)then category="gt" ;
	else category=catx("_",font,quality);
run;

proc sort data=temp_all;
	by doc;
run;

/*transpose to wide for edit distances -- identical to upstream*/
proc transpose data=temp_all out=all_transpose(drop=_name_) prefix=text_;
	id category;
	by doc;
	var text;
run;

proc print data=all_transpose;
	title "Scanned vs. ground-truth text, wide by document";
run;

/* Modified-Levenshtein edit distance, ported from the PROC IML block in
   FullModifiedLevenshtein.sas. Same DP recurrence (insert/delete cost 1,
   replace cost 2) and the same backtrace/print structure as upstream.
   The upstream `chop` helper called SUBSTR(scalar, vector-of-positions, 1)
   expecting it to broadcast into a character vector (one element per
   position), which is documented SAS/IML SUBSTR behavior; Jenner does not
   currently broadcast that way (filed as a regression test), so `chop`
   here builds the same vector with an explicit position-by-position loop
   instead -- same result, no reliance on the broadcast form. */
proc iml worksize=4000000;

use Work.All_transpose;
read all var {doc text_arial_high text_tnr_low text_gt};
close Work.All_transpose;

start chop(s);
  n = length(s);
  v = j(1, n, ' ');
  do k = 1 to n;
    v[k] = substr(s, k, 1);
  end;
  return (v);
finish;

do rec = 1 to nrow(doc);
  gt = strip(text_gt[rec]);
  if text_arial_high[rec] ^= '' then pd = strip(text_arial_high[rec]);
  else pd = strip(text_tnr_low[rec]);

  pd_chopped = chop(pd);
  gt_chopped = chop(gt);

  n1 = ncol(pd_chopped);
  n2 = ncol(gt_chopped);

  d = j(n1 + 1, n2 + 1, 0);
  do i = 1 to n1;
    d[i, 1] = i;
  end;
  do j = 1 to n2;
    d[1, j] = j;
  end;
  do i = 1 to n1;
    do j = 1 to n2;
      if pd_chopped[i] = gt_chopped[j] then cost = 0;
      else cost = 2;
      d[i + 1, j + 1] = min(d[i,j + 1] + 1,
                             d[i + 1,j] + 1,
                             d[i,j] + cost);
    end;
  end;

  edit_distance = d[n1 + 1, n2 + 1];
  print doc[rec] pd gt edit_distance;
end;

quit;
