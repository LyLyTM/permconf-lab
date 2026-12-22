# permconf-lab — tập dự đoán conformal cho hoán vị dạng đồ thị matching

Mô phỏng chính xác quy mô nhỏ cơ chế của **Conformal Prediction Sets for
Permutations as Bipartite Matching Graphs**
([arXiv:2612.34712](https://arxiv.org/abs/2612.34712), nộp 21/12/2026).
Chỉ đọc abstract nên đây là **tái dựng tường minh**, không phải tái lập
bài báo: điểm bottleneck (cạnh xấu nhất được chọn) biến tập hoán vị được
nhận ở mọi ngưỡng thành đúng tập perfect matching của một đồ thị hai
phía tối đa `n^2` cạnh; split conformal chọn ngưỡng cho độ phủ biên mẫu
hữu hạn. Mọi số đều chính xác (`Fraction`, DP bitmask đếm permanent,
vét cạn hoán vị làm oracle), thư viện chuẩn thuần.

## Mô hình

- Ma trận điểm không tương hợp `s[i][j]` (`Fraction`). Điểm của hoán vị
  `pi`: bottleneck `max_i s[i][pi(i)]`, so với tổng, cạnh lớn thứ hai,
  cạnh nhỏ nhất. Tập ngưỡng `{pi : điểm(pi) <= t}`.
- Đồ thị ngưỡng: cạnh `i-j` chấp nhận được khi `s[i][j] <= t`. Truy vấn
  không liệt kê: đếm perfect matching (DP bitmask), một matching đại
  diện (đường tăng), đối tác khả thi từng hàng (cạnh *allowed* qua đặc
  trưng Dulmage–Mendelsohn/SCC), biên phân phối cạnh dưới hoán vị đều
  (DP xuôi/ngược), Hall violator khi tập rỗng, ngưỡng bottleneck tối
  thiểu (bài toán gán bottleneck).
- Split conformal: ngưỡng là thống kê thứ tự thứ
  `k = ceil((m+1)(1-alpha))` của điểm hiệu chuẩn; `k > m` cho ngưỡng vô
  hạn (đồ thị đầy đủ). Độ phủ chính xác liệt kê mọi vector đếm hiệu
  chuẩn với trọng số đa thức — kể cả hoà điểm rời rạc, độ phủ điều kiện
  theo nhóm, và lệch phân phối.
- Mô hình sorting: `s[i][j] = |j - (i + eps[i])|`, `eps in {-1,0,1}`;
  phân phối điểm của hoán vị đúng liệt kê chính xác `3^8` mẫu nhiễu.

## Phát hiện chính (benchmark 8 bảng, ~4 giây)

- **Chỉ bottleneck biểu diễn được bằng đồ thị — và các điểm khác thua
  xa.** Census 40 ma trận ngẫu nhiên `n=4`, mọi ngưỡng phân biệt:
  bottleneck biểu diễn được 188/188 (100%), tổng 175/555 (31,5%), cạnh
  lớn thứ hai 113/221 (51,1%), cạnh nhỏ nhất 69/183 (37,7%). Phản ví dụ
  tường minh cho điểm tổng: hai hoán vị tổng 10 được nhận, nhưng tái hợp
  cạnh của chúng có tổng 20 bị loại — trong khi bottleneck của tái hợp
  vẫn 5 nên được nhận. Tính chất tái hợp (mọi perfect matching ghép từ
  cạnh của hoán vị được nhận phải được nhận) là điều kiện cần và đủ, và
  chỉ dạng bottleneck thỏa mãn nó ở mọi ngưỡng.
- **Nén theo cấp số nhân.** Band sorting `n=20`, nửa độ rộng `w=3`: 128
  cạnh biểu diễn 1.421.566.698 hoán vị được nhận (log10 = 9,15); `w=2`:
  94 cạnh / 10.423.761 hoán vị. Abstract báo ~149 cạnh / trung vị
  2,99e12 hoán vị trên dữ liệu sorting thật — cùng cơ chế, band đều ở đây
  cho số nhỏ hơn vì mơ hồ bị giới hạn trong dải.
- **Truy vấn đối tác khả thi không cần liệt kê, và cạnh chết tỉa được.**
  Đặc trưng SCC khớp vét cạn 300/300 đồ thị `n=7, p=1/2`. Tỉ lệ cạnh
  không thuộc perfect matching nào: trung bình 11,1% ở `n=7, p=1/2`;
  cạnh sống/cạnh ở `n=9` là 0,768 (`p=1/3`), 0,954 (`p=1/2`), 0,999
  (`p=2/3`) — đồ thị thưa càng nhiều cạnh chết, tỉa chúng giữ nguyên số
  đếm chính xác.
- **Hoà điểm rời rạc làm độ phủ bảo thủ rõ rệt.** Phân phối điểm 4 nguyên
  tử, `m=19, alpha=0,1`: độ phủ chính xác 0,9629 so danh nghĩa 0,9000
  (liên tục sẽ đúng `k/(m+1) = 0,9000`); `m=49` vẫn 0,9687 — tăng mẫu
  hiệu chuẩn không khử được bảo thủ do hoà, chỉ điểm mịn hơn mới khử.
  `alpha` quá nhỏ so `m` (`m=9, alpha=0,05`): `k=10 > m`, ngưỡng vô hạn,
  tập dự đoán là toàn bộ `n!` hoán vị — giá mẫu hữu hạn của bảo đảm.
- **Độ phủ biên đạt không nói gì về điều kiện.** Hỗn hợp 90% instance dễ
  (điểm 0/1) + 10% khó (điểm 2/4), `m=19, alpha=0,1`: độ phủ biên chính
  xác 0,9412 nhưng điều kiện trên nhóm khó chỉ **0,4125** (dễ: 1,0000).
  Dịch phân phối điểm test `+1/+2` so hiệu chuẩn: độ phủ 0,9922 →
  0,7345 → 0,2422 — bảo đảm conformal vỡ đúng chỗ giả định hoán đổi được
  vỡ, không có đệm an toàn ẩn.
- **Biểu diễn được không phải trả giá bằng kích thước — ở mô hình này
  ngược lại.** Cùng mức phân vị quần thể của điểm hoán vị đúng
  (`n=8`, 120 instance): mức 0,50 tập bottleneck trung bình 18,5 hoán vị
  so tập tổng 27,7; mức 0,90: 18,5 so 136,0; mức 0,99: 18,5 so 262,0.
  Điểm tổng cho phép một cạnh lệch rất xa bù bằng các cạnh còn lại,
  bottleneck cấm đúng điều đó; ngưỡng bottleneck bão hoà tại độ lệch
  tối đa của mô hình nhiễu nên kích thước đứng yên theo mức. (Kết luận
  phụ thuộc mô hình nhiễu: nhiễu đuôi nặng một cạnh sẽ đảo chiều.)
- **Tập rỗng có chứng chỉ Hall.** Đồ thị `n=8, p=1/3`: 156/300 không có
  perfect matching và cả 156 đều có Hall violator tường minh. Instance
  lệch `+-3`: ngưỡng `t=1` cho 16 cạnh nhưng 0 hoán vị (min bottleneck
  = 2, tại đó 42 hoán vị) — nhiều cạnh không đồng nghĩa có gán hoàn
  chỉnh, và instance khó hơn hiệu chuẩn có thể nhận tập rỗng.
- **Định vị mơ hồ đọc được từ đồ thị.** Khối `[1,1,6]`: 38 cạnh, 720
  hoán vị, đối tác/hàng `[1,1,6,6,6,6,6,6]` — hai hàng đầu đã chốt, mơ
  hồ nằm trọn trong khối 6. Band `n=10, w=2`: 2.177 hoán vị, đối
  tác/hàng 3–5, biên phân phối cạnh trải 0,1566–0,4281 và tổng biên mỗi
  hàng/cột đúng 1 chính xác.

## Chạy

```bash
python3 -m benchmarks.bench          # 8 bảng, ~4 giây
python3 -m unittest discover -s tests  # 20 test
```

## Giới hạn

Chỉ đọc abstract: định nghĩa điểm, cách xử lý hoà/ngẫu nhiên hoá ngưỡng,
và thí nghiệm keypoint/sorting thật của bài báo chưa được đối chiếu toàn
văn. Mô hình sorting ở đây là band đều + nhiễu rời rạc nhỏ; số nén và
so sánh bottleneck/tổng phụ thuộc mô hình nhiễu đó. Độ phủ điều kiện
theo nhóm chỉ minh hoạ giới hạn của bảo đảm biên, không phải phương pháp
hiệu chuẩn theo nhóm (Mondrian) của bài báo nếu có.

## English summary

Exact small-scale simulation of conformal prediction sets for permutations
as bipartite matching graphs (arXiv:2612.34712, abstract only). Census:
only the bottleneck score is graph-representable at every threshold
(188/188 vs 31.5% for sum, 51.1% for second-max). A 128-edge band graph
at n=20 represents 1.42e9 accepted permutations; SCC allowed-edge queries
match brute force 300/300 and dead edges prune without changing counts.
Exact split-conformal coverage shows discreteness conservativeness
(0.9629 vs nominal 0.90 at m=19), conditional-coverage collapse for a
rare hard group (0.4125 vs marginal 0.9412), and shift fragility
(0.9922 -> 0.2422). At matched population quantiles in the sorting model
the representable bottleneck set is far smaller than the sum set
(18.5 vs 262.0 at level 0.99). Pure standard library, exact `Fraction`
arithmetic, 20 tests.
