# Additional candidate packings, 26 December 2026

35 separate entries beat the Packomania tables read on 26 December. There are 22 nonagons and 13 dodecagons with 74 to 110 circles. Relative gains range from 3.1529e-8 to 0.0030462. None repeats a key in the first batch. The pending list cannot rule out earlier unpublished improvements. No optimality claim. Nothing submitted.

The search used pack2d.cpp with a separate working directory. In 457 seconds it tried 69 entries. Timing affects which packings it finds. The saved coordinates are the reproducible result. AI assistants helped with the search and checks.

From the project root in PowerShell, set $w to "$env:LOCALAPPDATA/moonshot-work/pack2". Compile the parent pack2d.cpp with g++ -std=c++17 -O3 -static into $w/bin/pack2d.exe. Use one thread and run each long command under python .moonshot-local/slot.py --mem 520 -- . Run search.py refresh cno cdd, search.py search, finish.py refine and finish.py check with Python from this directory's path. Use a separate copy for a new search. The check step refreshes the published radii and author tables, writes the records and builds batch2.zip under $w.

For read-only verification of this set after refreshing the tables, use the following commands in PowerShell.

    $p = 'moonshot/packings'
    $w = "$env:LOCALAPPDATA/moonshot-work/pack2"
    $files = (Get-ChildItem "$p/batch2/pck/*.pck").FullName
    python .moonshot-local/slot.py --mem 160 -- python -I "$p/check50.py" --live "$w/live" @files
    python .moonshot-local/slot.py --mem 160 -- python -I "$p/lead_check.py" "$w/live" @files

Both checks passed on all 35 entries. The second checks squared separations as exact fractions and distances to polygon edges at 60 digits. Both 20-circle controls matched the published values to within 3e-12 relative. The decimal checker rejected coincident centres in both containers.

Sources: https://www.packomania.com/cno/txt/radius.txt and https://www.packomania.com/cdd/txt/radius.txt . Check https://www.packomania.com/pending-requests.html before sending.
