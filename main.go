package main

import (
	"bufio"
	"encoding/json"
	"fmt"
	"io"
	"log"
	"net/http"
	"os"
	"strconv"
	"strings"
	"sync"
	"time"
)

type strukturdna struct {
	id       int    `json:"id"`
	dna      string `json:"dna"`
	protein  string `json:"protein"`
	idkelas  int    `json:"idkelas"`
	namakelas string `json:"className"`
}

type DatasetStore struct {
	mu            sync.RWMutex
	Loaded        bool
	FileName      string
	Records       []strukturdna
	Corpusprotein string
	ClassCounts   map[int]int
}

var store = &DatasetStore{
	ClassCounts: make(map[int]int),
}

var nokelompokprotein = map[int]string{
	0: "G protein-Coupled Receptors",
	1: "Tyrosine Kinase",
	2: "Tyrosine Phosphatase",
	3: "Synthetase",
	4: "Synthase",
	5: "Ion Channel",
	6: "Transcription Factor",
}

/*Tabel macam2 bentuk codon pada DNA yang nantinya akan di terjemahkan ke dlm mRNA*/
var bentukcodon = map[string]byte{
	"TTT": 'F', "TTC": 'F', "TTA": 'L', "TTG": 'L',
	"CTT": 'L', "CTC": 'L', "CTA": 'L', "CTG": 'L',
	"ATT": 'I', "ATC": 'I', "ATA": 'I', "ATG": 'M',
	"GTT": 'V', "GTC": 'V', "GTA": 'V', "GTG": 'V',
	"TCT": 'S', "TCC": 'S', "TCA": 'S', "TCG": 'S',
	"CCT": 'P', "CCC": 'P', "CCA": 'P', "CCG": 'P',
	"ACT": 'T', "ACC": 'T', "ACA": 'T', "ACG": 'T',
	"GCT": 'A', "GCC": 'A', "GCA": 'A', "GCG": 'A',
	"TAT": 'Y', "TAC": 'Y', "TAA": '*', "TAG": '*',
	"CAT": 'H', "CAC": 'H', "CAA": 'Q', "CAG": 'Q',
	"AAT": 'N', "AAC": 'N', "AAA": 'K', "AAG": 'K',
	"GAT": 'D', "GAC": 'D', "GAA": 'E', "GAG": 'E',
	"TGT": 'C', "TGC": 'C', "TGA": '*', "TGG": 'W',
	"CGT": 'R', "CGC": 'R', "CGA": 'R', "CGG": 'R',
	"AGT": 'S', "AGC": 'S', "AGA": 'R', "AGG": 'R',
	"GGT": 'G', "GGC": 'G', "GGA": 'G', "GGG": 'G',
}

func terjemahdnakeasamamino(dna string, frame int) string { 
/*I.S terdefinisi string DNA dan bilangan frame 
F.S mengembalikan string (1 huruf) asam amino hasil terjemahan DNA dan mengembalikan "" kalau DNA terlalu pendek*/
	var offset, i int
	var clean, codon string 
	var aa byte
	var ok bool
	var sb strings.Builder
	clean = strings.ToUpper(strings.TrimSpace(dna))
	offset = 0
	if frame == 2 {
		offset = 1
	} else if frame == 3 {
		offset = 2
	}
	if len(clean) < offset+3 {
		return ""
	}

	sb.Grow((len(clean) - offset) / 3)
	for i=offset; i+3<=len(clean); i=i+3 {
		codon = clean[i : i+3]  /*slicing boleh g? soalnya mau baca 3 karakter*/
		aa, ok = bentukcodon[codon]
		if ok {
			sb.WriteByte(aa)
		} else {
			sb.WriteByte('X')
		}
	}
	return sb.String()
}

func pencarian_iteratif(asamamino, dicari string) ([]int, int) {
/*I.S terdefinisi string text asam amino, dan string dicari (pola asam amino yang ingin dicari)
F.S mengembalikan indeks dimana pola asam amino itu ketemu dan count (berapa kali dia melakukan perbandingan)*/
	var n, m, i, j, limit, count int
	var cocok bool 
	var matches []int /*slicing*/ 
	n = len(asamamino)
	m = len(dicari)
	count = 0
	if m == 0 || m > n {
		return matches, count
	}
	limit = n - m
	for i=0; i<=limit; i=i+1 {
		cocok = true
		j = 0
		for j < m && cocok{
			count = count + 1
			if asamamino[i+j] != dicari[j] {
				cocok = false
			}else{
				j=j+1
			}
			
		}
		if cocok {
			matches = append(matches, i)
		}
	}
	return matches, count
}

func matchAtRecursive(asamamino, dicari string, i, j int, count *int) bool {
	if j == len(dicari) {
		return true
	}
	*count++
	if asamamino[i+j] != dicari[j] {
		return false
	}
	return matchAtRecursive(asamamino, dicari, i, j+1, count)
}

func searchRecursive(asamamino, dicari string, i int, matches *[]int, count *int) {
	if i > len(asamamino)-len(dicari) {
		return
	}
	if matchAtRecursive(asamamino, dicari, i, 0, count) {
		*matches = append(*matches, i)
	}
	searchRecursive(asamamino, dicari, i+1, matches, count)
}

func NaiveSearchRecursive(asamamino, dicari string) ([]int, int) {
	n := len(asamamino)
	m := len(dicari)
	count := 0
	var matches []int

	if m == 0 || m > n {
		return matches, count
	}

	searchRecursive(asamamino, dicari, 0, &matches, &count)
	return matches, count
}

func loadDatasetFromReader(r io.Reader, fileName string) (int, error) {
	scanner := bufio.NewScanner(r)
	scanner.Buffer(make([]byte, 0, 1024*1024), 16*1024*1024)

	var records []strukturdna
	var corpusBuilder strings.Builder
	counts := make(map[int]int)

	lineNum := 0
	idCounter := 1
	for scanner.Scan() {
		line := strings.TrimSpace(scanner.Text())
		lineNum++
		if line == "" {
			continue
		}
		lower := strings.ToLower(line)
		if lineNum == 1 && strings.HasPrefix(lower, "sequence") {
			continue
		}

		parts := strings.Fields(line)
		if len(parts) == 0 {
			continue
		}
		dnaSeq := strings.ToUpper(parts[0])
		idkelas := -1
		if len(parts) >= 2 {
			if parsed, err := strconv.Atoi(parts[1]); err == nil {
				idkelas = parsed
			}
		}

		proteinSeq := terjemahdnakeasamamino(dnaSeq, 1)
		label, ok := nokelompokprotein[idkelas]
		if !ok {
			if idkelas >= 0 {
				label = fmt.Sprintf("Kelas %d", idkelas)
			} else {
				label = "Tidak Diketahui"
			}
		}

		records = append(records, strukturdna{
			id:       idCounter,
			dna:      dnaSeq,
			protein:  proteinSeq,
			idkelas:  idkelas,
			namakelas: label,
		})
		counts[idkelas]++
		if corpusBuilder.Len() < 150000 {
			corpusBuilder.WriteString(proteinSeq)
		}
		idCounter++
	}

	if err := scanner.Err(); err != nil {
		return 0, err
	}

	store.mu.Lock()
	store.Loaded = len(records) > 0
	store.FileName = fileName
	store.Records = records
	store.Corpusprotein = corpusBuilder.String()
	store.ClassCounts = counts
	store.mu.Unlock()

	return len(records), nil
}

func tryAutoLoadHumanTxt() {
	file, err := os.Open("human.txt")
	if err != nil {
		log.Printf("Info: human.txt belum ditemukan di folder server (%v). Bisa diunggah lewat web.", err)
		return
	}
	defer file.Close()

	count, err := loadDatasetFromReader(file, "human.txt")
	if err != nil {
		log.Printf("Gagal membaca human.txt: %v", err)
		return
	}
	log.Printf("Berhasil memuat human.txt secara otomatis: %d sekuens dna.", count)
}

func buildTestSequence(scenario string, n int) string {
	if n < 1 {
		n = 1
	}
	if n > 30000 {
		n = 30000
	}

	switch scenario {
	case "worst":
		return strings.Repeat("A", n)
	case "best":
		return strings.Repeat("G", n)
	default: // "average" -> korpus protein dari human.txt
		store.mu.RLock()
		corpus := store.Corpusprotein
		store.mu.RUnlock()
		if len(corpus) == 0 {
			return ""
		}
		return repeatToLength(corpus, n)
	}
}

func repeatToLength(base string, n int) string {
	if len(base) >= n {
		return base[:n]
	}
	var sb strings.Builder
	sb.Grow(n)
	for sb.Len() < n {
		remaining := n - sb.Len()
		if remaining >= len(base) {
			sb.WriteString(base)
		} else {
			sb.WriteString(base[:remaining])
		}
	}
	return sb.String()
}

func measureAlgorithm(fn func(string, string) ([]int, int), text, pattern string) (float64, []int, int) {
	matches, comparisons := fn(text, pattern)

	reps := 10
	if len(text) <= 200 {
		reps = 500
	} else if len(text) <= 1000 {
		reps = 150
	} else if len(text) <= 5000 {
		reps = 30
	}

	start := time.Now()
	for r := 0; r < reps; r++ {
		_, _ = fn(text, pattern)
	}
	elapsedNs := time.Since(start).Nanoseconds()
	avgMs := float64(elapsedNs) / float64(reps) / 1e6
	return avgMs, matches, comparisons
}

func writeJSON(w http.ResponseWriter, status int, payload interface{}) {
	w.Header().Set("Content-Type", "application/json; charset=utf-8")
	w.WriteHeader(status)
	_ = json.NewEncoder(w).Encode(payload)
}

func handleStatus(w http.ResponseWriter, r *http.Request) {
	store.mu.RLock()
	resp := map[string]interface{}{
		"loaded":       store.Loaded,
		"fileName":     store.FileName,
		"totalRecords": len(store.Records),
		"corpusLength": len(store.Corpusprotein),
	}
	store.mu.RUnlock()
	writeJSON(w, http.StatusOK, resp)
}

func handleUpload(w http.ResponseWriter, r *http.Request) {
	if r.Method != http.MethodPost {
		writeJSON(w, http.StatusMethodNotAllowed, map[string]string{"error": "Gunakan metode POST"})
		return
	}
	if err := r.ParseMultipartForm(64 << 20); err != nil {
		writeJSON(w, http.StatusBadRequest, map[string]string{"error": "Gagal membaca file upload: " + err.Error()})
		return
	}
	file, header, err := r.FormFile("file")
	if err != nil {
		writeJSON(w, http.StatusBadRequest, map[string]string{"error": "Field 'file' tidak ditemukan"})
		return
	}
	defer file.Close()

	count, err := loadDatasetFromReader(file, header.Filename)
	if err != nil {
		writeJSON(w, http.StatusInternalServerError, map[string]string{"error": "Gagal memproses dataset: " + err.Error()})
		return
	}

	writeJSON(w, http.StatusOK, map[string]interface{}{
		"message":      fmt.Sprintf("Berhasil memuat %d sekuens dna dari %s", count, header.Filename),
		"totalRecords": count,
		"fileName":     header.Filename,
	})
}

type BenchmarkRequest struct {
	Mode     string `json:"mode"`     // "both", "iterative", "recursive"
	Scenario string `json:"scenario"` // "average", "worst", "best"
	Sizes    []int  `json:"sizes"`
	Pattern  string `json:"pattern"`
}

type BenchmarkRow struct {
	N           int     `json:"n"`
	M           int     `json:"m"`
	Pattern     string  `json:"pattern"`
	Scenario    string  `json:"scenario"`
	Matches     int     `json:"matches"`
	Comparisons int     `json:"comparisons"`
	IterMs      float64 `json:"iterMs"`
	RecMs       float64 `json:"recMs"`
	Ratio       float64 `json:"ratio"`
	HasIter     bool    `json:"hasIter"`
	HasRec      bool    `json:"hasRec"`
}

func handleBenchmark(w http.ResponseWriter, r *http.Request) {
	if r.Method != http.MethodPost {
		writeJSON(w, http.StatusMethodNotAllowed, map[string]string{"error": "Gunakan metode POST"})
		return
	}
	var req BenchmarkRequest
	if err := json.NewDecoder(r.Body).Decode(&req); err != nil {
		writeJSON(w, http.StatusBadRequest, map[string]string{"error": "Format JSON tidak valid"})
		return
	}
	if len(req.Sizes) == 0 {
		req.Sizes = []int{10, 50, 100, 500, 1000, 5000}
	}
	mode := req.Mode
	if mode != "iterative" && mode != "recursive" {
		mode = "both"
	}
	pat := strings.ToUpper(strings.TrimSpace(req.Pattern))
	if pat == "" {
		if req.Scenario == "worst" {
			pat = "AAAAAAAAAM"
		} else {
			pat = "MPQL"
		}
	}

	results := make([]BenchmarkRow, 0, len(req.Sizes))
	for _, sz := range req.Sizes {
		if sz < 1 {
			continue
		}
		if sz > 30000 {
			sz = 30000
		}
		text := buildTestSequence(req.Scenario, sz)
		row := BenchmarkRow{
			N:        len(text),
			M:        len(pat),
			Pattern:  pat,
			Scenario: req.Scenario,
		}

		var matches []int
		if mode == "iterative" || mode == "both" {
			ms, mPos, comps := measureAlgorithm(pencarian_iteratif, text, pat)
			row.IterMs = ms
			row.HasIter = true
			row.Comparisons = comps
			matches = mPos
		}
		if mode == "recursive" || mode == "both" {
			ms, mPos, comps := measureAlgorithm(NaiveSearchRecursive, text, pat)
			row.RecMs = ms
			row.HasRec = true
			if !row.HasIter {
				row.Comparisons = comps
				matches = mPos
			}
		}
		row.Matches = len(matches)
		if row.HasIter && row.HasRec && row.IterMs > 0 {
			row.Ratio = row.RecMs / row.IterMs
		}
		results = append(results, row)
	}

	writeJSON(w, http.StatusOK, map[string]interface{}{
		"results": results,
	})
}

type DatasetSearchRequest struct {
	Pattern     string `json:"pattern"`
	ClassFilter string `json:"classFilter"`
	Frame       int    `json:"frame"`
	Limit       int    `json:"limit"`
}

type DatasetMatchItem struct {
	ID             int    `json:"id"`
	IDKelas        int    `json:"classId"`
	ClassName      string `json:"className"`
	ProteinLength  int    `json:"proteinLength"`
	MatchCount     int    `json:"matchCount"`
	MatchPositions []int  `json:"matchPositions"`
	ProteinPreview string `json:"proteinPreview"`
}

func handleDatasetSearch(w http.ResponseWriter, r *http.Request) {
	if r.Method != http.MethodPost {
		writeJSON(w, http.StatusMethodNotAllowed, map[string]string{"error": "Gunakan metode POST"})
		return
	}
	var req DatasetSearchRequest
	if err := json.NewDecoder(r.Body).Decode(&req); err != nil {
		writeJSON(w, http.StatusBadRequest, map[string]string{"error": "Format JSON tidak valid"})
		return
	}
	pat := strings.ToUpper(strings.TrimSpace(req.Pattern))
	if pat == "" {
		writeJSON(w, http.StatusBadRequest, map[string]string{"error": "Pola asam amino tidak boleh kosong"})
		return
	}
	frame := req.Frame
	if frame < 1 || frame > 3 {
		frame = 1
	}
	limit := req.Limit
	if limit <= 0 || limit > 200 {
		limit = 50
	}
	filterClass := -1
	if req.ClassFilter != "" && req.ClassFilter != "all" {
		if parsed, err := strconv.Atoi(req.ClassFilter); err == nil {
			filterClass = parsed
		}
	}

	store.mu.RLock()
	if !store.Loaded || len(store.Records) == 0 {
		store.mu.RUnlock()
		writeJSON(w, http.StatusBadRequest, map[string]string{"error": "Dataset human.txt belum dimuat. Unggah human.txt terlebih dahulu."})
		return
	}
	records := store.Records
	store.mu.RUnlock()

	type candidate struct {
		rec     strukturdna
		protein string
	}
	candidates := make([]candidate, 0, len(records))
	for _, rec := range records {
		if filterClass >= 0 && rec.idkelas != filterClass {
			continue
		}
		prot := rec.protein
		if frame != 1 {
			prot = terjemahdnakeasamamino(rec.dna, frame)
		}
		candidates = append(candidates, candidate{rec: rec, protein: prot})
	}

	startIter := time.Now()
	totalOccurrences := 0
	totalComparisons := 0
	matchedSequences := 0
	items := make([]DatasetMatchItem, 0, limit)

	for _, c := range candidates {
		pos, comps := pencarian_iteratif(c.protein, pat)
		totalComparisons += comps
		if len(pos) > 0 {
			matchedSequences++
			totalOccurrences += len(pos)
			if len(items) < limit {
				preview := c.protein
				if len(preview) > 260 {
					preview = preview[:260]
				}
				posPreview := pos
				if len(posPreview) > 15 {
					posPreview = posPreview[:15]
				}
				items = append(items, DatasetMatchItem{
					ID:             c.rec.id,
					IDKelas:        c.rec.idkelas,
					ClassName:      c.rec.namakelas,
					ProteinLength:  len(c.protein),
					MatchCount:     len(pos),
					MatchPositions: posPreview,
					ProteinPreview: preview,
				})
			}
		}
	}
	iterMs := float64(time.Since(startIter).Nanoseconds()) / 1e6

	startRec := time.Now()
	for _, c := range candidates {
		_, _ = NaiveSearchRecursive(c.protein, pat)
	}
	recMs := float64(time.Since(startRec).Nanoseconds()) / 1e6

	writeJSON(w, http.StatusOK, map[string]interface{}{
		"pattern":          pat,
		"frame":            frame,
		"scannedSequences": len(candidates),
		"matchedSequences": matchedSequences,
		"totalOccurrences": totalOccurrences,
		"totalComparisons": totalComparisons,
		"iterMs":           iterMs,
		"recMs":            recMs,
		"items":            items,
	})
}

func main() {
	tryAutoLoadHumanTxt()

	http.HandleFunc("/", func(w http.ResponseWriter, r *http.Request) {
		if r.URL.Path != "/" && r.URL.Path != "/index.html" {
			http.NotFound(w, r)
			return
		}
		http.ServeFile(w, r, "index.html")
	})

	http.HandleFunc("/style.css", func(w http.ResponseWriter, r *http.Request) {
		w.Header().Set("Content-Type", "text/css; charset=utf-8")
		http.ServeFile(w, r, "style.css")
	})

	http.HandleFunc("/api/status", handleStatus)
	http.HandleFunc("/api/upload", handleUpload)
	http.HandleFunc("/api/benchmark", handleBenchmark)
	http.HandleFunc("/api/dataset/search", handleDatasetSearch)

	port := os.Getenv("PORT")
	if port == "" {
		port = "8080"
	}

	log.Printf("Server Go berjalan pada port :%s", port)
	if err := http.ListenAndServe(":"+port, nil); err != nil {
		log.Fatalf("Server berhenti: %v", err)
	}
}